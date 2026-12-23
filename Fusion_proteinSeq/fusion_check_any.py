#!/usr/bin/env python3
"""
fusion_check_any.py  -  look for any gene fusion in your own BAM and VCF

NEEDS  Python 3.6 or newer. Nothing to install; no internet used.

PUT THESE IN ONE FOLDER
  sample.bam + sample.bam.bai   your reads
  hg19.fa    + hg19.fa.fai      the genome the BAM was aligned to
  genes.gtf  (or .gtf.gz)       gene and exon positions for the same genome
  fusions.txt                   the fusions to check, one per line (see below)
  sample.vcf (or .vcf.gz)       optional

fusions.txt  -  the gene that comes FIRST in the fusion is written first:
  CDC27  chr17:45247283  RPS6KB1  chr17:58003796
  To choose the transcripts yourself, add their two names at the end of the line.

RUN  (choose the kind of data in the BAM)
  python fusion_check_any.py --rna      RNA sequencing: the breakpoints are the spliced join
  python fusion_check_any.py --dna      DNA sequencing: the breakpoints are the break in the chromosome
  python fusion_check_any.py            asks you to choose
  The files can also be named:
  python fusion_check_any.py --rna sample.bam sample.vcf hg19.fa genes.gtf fusions.txt

RESULT, for each fusion:  GENE1-GENE2_1.txt  and  GENE1-GENE2_1.html (picture; open in a browser)
Files are only read, never changed. Read names, sample names and genotypes are not
written to the results. The results do contain sequence from the sample.
"""
import collections, glob, gzip, html, os, re, struct, sys, zlib

MIN_MAPQ = 20          # reads mapped less surely than this are counted apart
PAD = 5000             # also search this far outside each gene
ARM = 12               # bases a read must show on each side of the join
SNAP = 2               # a breakpoint this close to an exon edge is taken as the edge

ARGS = [a for a in sys.argv[1:] if not a.startswith("-")]
FLAGS = [a.lower().lstrip("-") for a in sys.argv[1:] if a.startswith("-")]

def finish():
    if not ARGS and sys.stdin and sys.stdin.isatty():
        try: input("\nPress Enter to close.")
        except EOFError: pass
def stop(msg):
    print("\nSTOPPED: " + msg); finish(); sys.exit(1)

# ---------------- small BAM reader (standard library only) ----------------
class Bam:
    def __init__(self, path, bai):
        self.f = open(path, "rb"); self.raw = b""; self.i = 0; self.at = self.nxt = 0
        self.seek(0)
        if self.read(4) != b"BAM\x01": stop("%s is not a BAM file." % path)
        self.read(self.i32())
        self.refs = []
        for _ in range(self.i32()):
            n = self.read(self.i32())[:-1].decode(); self.refs.append((n, self.i32()))
        self.index = self.load(bai)
    def block(self, off):
        self.f.seek(off); h = self.f.read(12)
        if len(h) < 12: self.raw = b""; self.at = off; self.nxt = off; return False
        if h[:4] != b"\x1f\x8b\x08\x04": stop("the BAM file looks damaged, or does not match its BAI.")
        xl = struct.unpack("<H", h[10:12])[0]; x = self.f.read(xl); p = 0; size = None
        while p + 4 <= xl:
            l = struct.unpack("<H", x[p+2:p+4])[0]
            if x[p:p+2] == b"BC": size = struct.unpack("<H", x[p+4:p+6])[0] + 1
            p += 4 + l
        if size is None: stop("the BAM file is not in the standard compressed format.")
        body = self.f.read(size - 12 - xl)
        if len(body) < size - 12 - xl: stop("the BAM file is cut short.")
        self.raw = zlib.decompress(body[:-8], -15); self.at = off; self.nxt = off + size
        return True
    def seek(self, v): self.block(v >> 16); self.i = v & 0xffff
    def tell(self): return (self.at << 16) | self.i
    def read(self, n):
        out = []
        while n > 0:
            if self.i >= len(self.raw):
                if not self.block(self.nxt): break
                self.i = 0; continue
            part = self.raw[self.i:self.i+n]; out.append(part); self.i += len(part); n -= len(part)
        return b"".join(out)
    def i32(self): return struct.unpack("<i", self.read(4))[0]
    def load(self, bai):
        d = open(bai, "rb").read(); p = 8
        if d[:4] != b"BAI\x01": stop("%s is not a BAI file." % bai)
        u = lambda fmt, q: struct.unpack_from("<" + fmt, d, q)
        out = []
        for _ in range(u("i", 4)[0]):
            bins = {}; nb = u("i", p)[0]; p += 4
            for _ in range(nb):
                b, nc = u("Ii", p); p += 8
                c = u("%dQ" % (2*nc), p); p += 16*nc; bins[b] = list(zip(c[::2], c[1::2]))
            ni = u("i", p)[0]; p += 4; out.append((bins, u("%dQ" % ni, p))); p += 8*ni
        return out
    def fetch(self, rid, start, end):
        """alignments overlapping start..end (1-based, both included)"""
        b0, e0 = start - 1, end - 1
        bins, lin = self.index[rid]; want = [0]
        for base, sh in ((1,26),(9,23),(73,20),(585,17),(4681,14)):
            want += range(base + (b0 >> sh), base + (e0 >> sh) + 1)
        lo = lin[min(b0 >> 14, len(lin)-1)] if lin else 0
        merged = []
        for a, b in sorted(c for w in want for c in bins.get(w, ()) if c[1] > lo):
            if merged and a <= merged[-1][1]: merged[-1][1] = max(b, merged[-1][1])
            else: merged.append([a, b])
        for a, b in merged:
            self.seek(max(a, lo) if a < lo < b else a)
            while self.tell() < b:
                h = self.read(4)
                if len(h) < 4: break
                d = self.read(struct.unpack("<i", h)[0])
                r, pos = struct.unpack_from("<ii", d)
                if r != rid or pos > e0: break
                x = Read(d)
                if x.end >= start: yield x

NT = "=ACMGRSVTWYHKDBN"
class Read(object):
    def __init__(self, d):
        (self.rid, p, ln, self.mapq, _, nc, self.flag, ls, self.mrid, mp, _) = struct.unpack_from("<iiBBHHHiiii", d)
        self.pos = p + 1; self.mpos = mp + 1; q = 32
        self.name = d[q:q+ln-1]; q += ln
        self.cig = [(c >> 4, "MIDNSHP=X"[c & 15]) for c in struct.unpack_from("<%dI" % nc, d, q)]; q += 4*nc
        self.end = self.pos + max(1, reflen(self.cig)) - 1
        self._d = d; self._q = q; self._ls = ls
    @property
    def seq(self):
        b = self._d[self._q:self._q + (self._ls+1)//2]
        return "".join(NT[x >> 4] + NT[x & 15] for x in b)[:self._ls]
    def sa(self):
        d = self._d; p = self._q + (self._ls+1)//2 + self._ls
        size = {"A":1,"c":1,"C":1,"s":2,"S":2,"i":4,"I":4,"f":4}
        while p + 3 <= len(d):
            tag = d[p:p+2]; t = chr(d[p+2]); p += 3
            if t in "ZH":
                e = d.index(b"\0", p)
                if tag == b"SA": return d[p:e].decode()
                p = e + 1
            elif t == "B": p += 5 + size[chr(d[p])] * struct.unpack_from("<i", d, p+1)[0]
            else: p += size[t]
        return ""

def reflen(c): return sum(n for n, o in c if o in "MDN=X")
def break_side(pos, c):
    """where the alignment is cut, and which side of the cut is kept"""
    l = c[0][0] if c and c[0][1] in "SH" else 0; r = c[-1][0] if c and c[-1][1] in "SH" else 0
    return (pos, "right") if l >= r else (pos + reflen(c) - 1, "left")
def rc(s): return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
def bare(c): return "MT" if c in ("chrM", "M", "MT") else c[3:] if c.lower().startswith("chr") else c
CODE = dict(zip((a+b+c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
def protein(s):
    out = ""
    for i in range(0, len(s)-2, 3):
        a = CODE.get(s[i:i+3], "X")
        if a == "*": return out, True
        out += a
    return out, False

# ---------------- genome sequence ----------------
class Fasta:
    def __init__(self, path):
        if path.lower().endswith(".gz"): stop("the genome file must be unzipped (.fa, not .fa.gz).")
        fai = next((x for x in (path + ".fai", os.path.splitext(path)[0] + ".fai") if os.path.exists(x)), None)
        if not fai: stop("no .fai file found next to %s." % path)
        self.f = open(path, "rb"); self.ix = {}
        for l in open(fai):
            c = l.split("\t")
            if len(c) >= 5: self.ix[bare(c[0])] = tuple(int(x) for x in c[1:5])
    def get(self, chrom, a, b):
        n, off, lb, lw = self.ix[chrom]; a = max(1, a); b = min(n, b)
        if b < a: return ""
        p = lambda x: off + (x // lb) * lw + x % lb
        self.f.seek(p(a-1)); s = self.f.read(p(b-1) - p(a-1) + 1).decode()
        return s.replace("\n", "").replace("\r", "").upper()

# ---------------- transcripts ----------------
class Tx:
    def __init__(self, name, gene, chrom, strand):
        self.name, self.gene, self.chrom, self.minus = name, gene, chrom, strand == "-"
        self.ex = []; self.cds = []; self.cut = False
    def ready(self):
        self.ex = sorted(set(self.ex), reverse=self.minus)
        self.cds = sorted(set(self.cds), reverse=self.minus)
        self.cdslen = sum(b-a+1 for a, b, f in self.cds)
        if self.cds:
            a, b, f = self.cds[0]; self.start = b - f if self.minus else a + f
            a, b, f = self.cds[-1]; self.last = a if self.minus else b
        return self
    def place(self, p):
        """('exon', i) / ('intron', i = exon before it) / ('outside', 0), i counted from 0 along the gene"""
        for i, (a, b) in enumerate(self.ex):
            if a <= p <= b: return "exon", i
            if i + 1 < len(self.ex):
                c = self.ex[i+1]
                if (c[1] < p < a) if self.minus else (b < p < c[0]): return "intron", i
        return "outside", 0
    def say(self, p):
        k, i = self.place(p); return "outside the gene" if k == "outside" else "%s %d" % (k, i+1)
    def seq(self, fa, parts):
        return "".join(rc(fa.get(self.chrom, a, b)) if self.minus else fa.get(self.chrom, a, b) for a, b in parts)
    def offset(self, parts, p):
        """how many bases of `parts` lie before genome position p, or None if p is not in them"""
        o = 0
        for a, b in parts:
            if a <= p <= b: return o + (b - p if self.minus else p - a)
            o += b - a + 1
        return None

def read_gtf(path, genes):
    op = gzip.open if path.lower().endswith(".gz") else open
    found = {}; low = {g.upper() for g in genes}
    with op(path, "rt", errors="replace") as fh:
        for l in fh:
            if l[:1] == "#": continue
            c = l.rstrip("\r\n").split("\t")
            if len(c) < 9 or c[2] not in ("exon", "CDS"): continue
            g = re.search(r'gene_name "([^"]*)"', c[8]); i = re.search(r'gene_id "([^"]*)"', c[8])
            n = next((x.group(1) for x in (g, i) if x and x.group(1).upper() in low), None)
            if n is None: continue
            t = re.search(r'transcript_id "([^"]*)"', c[8])
            if not t: continue
            k = (t.group(1), c[0], c[6])
            if k not in found: found[k] = Tx(t.group(1), n.upper(), bare(c[0]), c[6])
            x = found[k]; a, b = int(c[3]), int(c[4])
            if c[2] == "exon": x.ex.append((a, b))
            else: x.cds.append((a, b, int(c[7]) if c[7] in "012" else 0))
            if "cds_start_NF" in c[8]: x.cut = True
    return [x.ready() for x in found.values() if x.ex]

def keep(tx, bp, first):
    """exon pieces kept for a break at bp. first=True: the 5' gene. returns (pieces, how, exon index)"""
    k, i = tx.place(bp)
    if k == "outside": return None
    if k == "intron": return (tx.ex[:i+1], "intron", i) if first else (tx.ex[i+1:], "intron", i+1)
    a, b = tx.ex[i]
    # the edge where this gene should be cut: end of the exon for the first gene, start for the second
    edge = (a if tx.minus else b) if first else (b if tx.minus else a)
    if abs(bp - edge) <= SNAP: return (tx.ex[:i+1] if first else tx.ex[i:]), "edge", i
    part = (bp, b) if (tx.minus == first) else (a, bp)
    return (tx.ex[:i] + [part] if first else [part] + tx.ex[i+1:]), "inside", i

class Model:
    """the predicted joined RNA and protein for one pair of transcripts"""
    def __init__(self, t5, k5, t3, k3, fa):
        self.t5, self.t3 = t5, t3; p5, self.h5, self.i5 = k5; p3, self.h3, self.i3 = k3
        self.mixed = {self.h5, self.h3} == {"inside", "intron"}
        if self.mixed:             # one break in an exon, one in an intron: assume whole exons are spliced
            if self.h5 == "inside": p5 = p5[:-1]; self.i5 -= 1
            else: p3 = p3[1:]; self.i3 += 1
        self.ok = bool(p5) and bool(p3)
        if not self.ok: return
        s5, s3 = t5.seq(fa, p5), t3.seq(fa, p3)
        self.rna = s5 + s3; self.j = len(s5)
        self.near = (p5[-1][1]-p5[-1][0]+1, p3[0][1]-p3[0][0]+1)
        self.atg = None; self.note = ""; self.frame = None
        cds3 = (t3.offset(p3, t3.start) if t3.cds else None)
        end3 = (t3.offset(p3, t3.last) if t3.cds else None)
        if t5.cds:
            o = t5.offset(p5, t5.start)
            if o is not None:
                self.atg = o; q = protein(self.rna[o:])
                if q[1] and o + 3*len(q[0]) + 3 <= self.j:
                    self.note = "The stop codon of %s comes before the join, so the protein is all %s." % (t5.gene, t5.gene); return
        if self.atg is not None:
            if end3 is None: self.note = "The kept part of %s has no coding sequence." % t3.gene
            elif cds3 is not None: self.note = "The join falls before the start codon of %s." % t3.gene; self.frame = (self.j + cds3 - self.atg) % 3 == 0
            else:                  # frame of the first kept base of the second gene
                before = self.cdsbefore(t3, p3); self.frame = (self.j - self.atg) % 3 == before % 3
        elif end3 is None: self.note = "No protein is predicted: no coding part with a start codon is kept."
        elif cds3 is not None:
            self.atg = self.j + cds3; self.note = "The start codon of %s is lost, but %s keeps its own, so normal %s protein is predicted." % (t5.gene, t3.gene, t3.gene)
        else:
            before = self.cdsbefore(t3, p3); i = self.j + (-before) % 3
            while i + 3 <= len(self.rna) and self.rna[i:i+3] not in ("ATG", "TAA", "TAG", "TGA"): i += 3
            if self.rna[i:i+3] == "ATG":
                self.atg = i; self.note = "No start codon comes from %s. Shown: a shortened %s from its first in-frame ATG. This is a guess." % (t5.gene, t3.gene)
            else: self.note = "No protein is predicted: no start codon is kept."
    @staticmethod
    def cdsbefore(t, parts):
        a, b = parts[0]; x = b if t.minus else a       # first kept base
        n = 0
        for c, d, f in t.cds:
            if t.minus: n += max(0, d - max(c, x + 1) + 1)
            else: n += max(0, min(d, x - 1) - c + 1)
        return n - t.cds[0][2]
    def translate(self, rna=None):
        return protein((rna or self.rna)[self.atg:]) if self.atg is not None else ("", False)

def finder(ref, j):
    """search a read for the 24 bases around the join, up to 2 mismatches"""
    pat = ref[j-ARM:j+ARM]
    if len(pat) < 2*ARM or "N" in pat: return lambda s: None
    seeds = [(k, pat[k:k+8]) for k in (0, 8, 16)]          # 2 mismatches leave one third untouched
    def find(s):
        best = None
        for k, w in seeds:
            p = s.find(w)
            while p >= 0:
                i = p - k
                if 0 <= i <= len(s) - len(pat):
                    m = sum(x != y for x, y in zip(s[i:i+len(pat)], pat))
                    if m <= 2 and (best is None or m < best[0]): best = (m, i + ARM)
                p = s.find(w, p + 1)
        return best[1] if best else None
    return find

def data_kind():
    """RNA, DNA or None (= decide from the reads)"""
    bad = [f for f in FLAGS if f not in ("rna", "dna", "auto")]
    if bad: stop("option --%s is not known. Use --rna, --dna or --auto." % bad[0])
    if len(set(FLAGS)) > 1: stop("choose only one of --rna, --dna and --auto.")
    if FLAGS: return None if FLAGS[0] == "auto" else FLAGS[0].upper()
    if not (sys.stdin and sys.stdin.isatty()): return None
    while True:
        try: a = input("Is the BAM from RNA or DNA sequencing?  Type RNA or DNA, or press Enter to let the script decide: ").strip().upper()
        except EOFError: return None
        if a in ("RNA", "R"): return "RNA"
        if a in ("DNA", "D"): return "DNA"
        if a in ("", "AUTO"): return None
        print("Please type RNA or DNA.")

# ---------------- choose the files ----------------
KINDS = (("BAM", (".bam",)), ("VCF", (".vcf", ".vcf.gz")), ("genome (.fa)", (".fa", ".fasta", ".fna")),
         ("gene (.gtf)", (".gtf", ".gtf.gz")), ("fusion list (fusions.txt)", (".txt",)))
def files():
    args = ARGS
    if not args and not glob.glob("*.bam"): os.chdir(os.path.dirname(os.path.abspath(__file__)))
    out = []
    for n, (what, ends) in enumerate(KINDS):
        if args: f = [a for a in args if a.lower().endswith(ends)]
        elif n == 4: f = [x for x in ("fusions.txt", "fusions.txt.txt") if os.path.exists(x)][:1]
        else: f = sorted(x for x in os.listdir(".") if x.lower().endswith(ends))
        if len(f) > 1: stop("more than one %s file (%s).\nName the files to use, for example:\n  python fusion_check_any.py sample.bam sample.vcf hg19.fa genes.gtf fusions.txt" % (what, ", ".join(f)))
        if not f and n != 1: stop("no %s file found.\nRun  python fusion_check_any.py --help  to see which files are needed." % what)
        if f and not os.path.exists(f[0]): stop("cannot find the file %s" % f[0])
        out.append(f[0] if f else None)
    return out

def fusion_lines(path):
    out = []
    with open(path, encoding="utf-8-sig", errors="replace") as fh:
        for n, l in enumerate(fh, 1):
            l = l.split("#")[0].strip()
            if not l: continue
            w = re.split(r"[\s;]+", l); p = [re.match(r"^((?:chr)?\w+):([\d,]+)$", x, re.I) for x in (w + [""]*4)[:4]]
            if len(w) not in (4, 6) or p[0] or not p[1] or p[2] or not p[3]:
                stop("line %d of %s is not understood:\n  %s\nWrite it like this:\n  CDC27  chr17:45247283  RPS6KB1  chr17:58003796" % (n, path, l))
            pos = [(bare(m.group(1)), int(m.group(2).replace(",", ""))) for m in (p[1], p[3])]
            out.append((w[0].upper(), pos[0], w[2].upper(), pos[1], w[4:] or None))
    if not out: stop("%s has no fusions in it." % path)
    return out

def choose(txs, gene, pos, want, first):
    here = [t for t in txs if t.gene == gene]
    if not here: return None, "gene %s is not in the GTF file. Check the spelling, or use the name the GTF uses." % gene
    here = [t for t in here if t.chrom == pos[0]]
    if not here: return None, "gene %s is not on chromosome %s in the GTF file." % (gene, pos[0])
    if want:
        here = [t for t in here if t.name == want or t.name.split(".")[0] == want.split(".")[0]]
        if not here: return None, "transcript %s of %s is not in the GTF file." % (want, gene)
    ok = [(t, keep(t, pos[1], first)) for t in here]
    ok = [(t, k) for t, k in ok if k and k[0]]
    if not ok: return None, "position %s:%d is not inside %s (%d-%d). Check the position and the genome version." % (pos[0], pos[1], gene, min(a for t in here for a, b in t.ex), max(b for t in here for a, b in t.ex))
    rank = {"edge": 0, "intron": 1, "inside": 2}
    ok.sort(key=lambda x: (rank[x[1][1]], not x[0].cds, x[0].cut, -x[0].cdslen, x[0].name))
    return ok, None

# ---------------- one fusion ----------------
def check(num, fus, B, fa, txs, vcf, mode):
    g5, pos5, g3, pos3, want = fus; out = []
    def say(s=""): print(s); out.append(s)
    title = "%s-%s" % (g5, g3); base = re.sub(r"[^\w.-]", "_", title) + "_%d" % num
    say(); say("FUSION %d: %s   chr%s:%d  |  chr%s:%d" % (num, title, pos5[0], pos5[1], pos3[0], pos3[1])); say("=" * 70)
    def quit(msg):
        say("NOT CHECKED: " + msg)
        with open(base + ".txt", "w", encoding="utf-8") as fh: fh.write("\n".join(out) + "\n")
    c5, e = choose(txs, g5, pos5, want and want[0], True)
    if e: return quit(e)
    c3, e = choose(txs, g3, pos3, want and want[1], False)
    if e: return quit(e)
    rids = {}
    for c in (pos5[0], pos3[0]):
        r = [i for i, (n, l) in enumerate(B.refs) if bare(n) == c]
        if not r: return quit("chromosome %s is not in the BAM." % c)
        if c not in fa.ix: return quit("chromosome %s is not in the genome file." % c)
        if B.refs[r[0]][1] != fa.ix[c][0]:
            return quit("the BAM and the genome file are different versions (chromosome %s has %d bases in the BAM and %d in the genome file)." % (c, B.refs[r[0]][1], fa.ix[c][0]))
        rids[c] = r[0]
    (t5, k5), (t3, k3) = c5[0], c3[0]
    M = Model(t5, k5, t3, k3, fa)
    if not M.ok: return quit("no whole exon is kept on one side, so the join cannot be predicted.")
    how = {"edge": "at the edge of exon %d", "intron": "in the intron next to exon %d", "inside": "inside exon %d"}
    say("%-10s ends   : %s, transcript %s (%s strand)" % (g5, how[k5[1]] % (k5[2]+1), t5.name, "-" if t5.minus else "+"))
    say("%-10s starts : %s, transcript %s (%s strand)" % (g3, how[k3[1]] % (k3[2]+1), t3.name, "-" if t3.minus else "+"))
    say("Predicted join    : %s exon %d | %s exon %d" % (g5, M.i5+1, g3, M.i3+1))
    if M.mixed: say("   note: one breakpoint is in an exon and the other in an intron, so this join is uncertain")
    # both breaks on the wrong exon edges: the genes were probably given the wrong way round
    a, b = keep(t5, pos5[1], False), keep(t3, pos3[1], True)
    if k5[1] != "edge" and k3[1] != "edge" and a and b and a[1] == b[1] == "edge":
        say("   WARNING: these positions fit %s first and %s second. Try the genes the other way round." % (g3, g5))

    def span(ts, c): return (c, min(a for t, k in ts for a, b in t.ex), max(b for t, k in ts for a, b in t.ex))
    G5, G3 = span(c5, pos5[0]), span(c3, pos3[0]); pad = PAD
    if G5[0] == G3[0] and max(G5[1], G3[1]) - min(G5[2], G3[2]) < 2*PAD + 1000:
        pad = 0; say("   note: the genes are neighbors, so normal reads can look like a fusion; read parts 2 and 3 with care")
    inside = lambda c, p, g: c == g[0] and g[1] - pad <= p <= g[2] + pad

    # sequences to look for: the spliced join, and the DNA join at the exact positions given
    def dna(t, p, first, n=60):
        up = t.minus == first
        s = fa.get(t.chrom, p, p+n-1) if up else fa.get(t.chrom, p-n+1, p)
        return rc(s) if t.minus else s
    look = [("rna", finder(M.rna, M.j), M.rna, M.j)]
    if "intron" in (k5[1], k3[1]):
        d = dna(t5, pos5[1], True); x = d + dna(t3, pos3[1], False); look.append(("dna", finder(x, len(d)), x, len(d)))
    edge5 = (lambda e: e[0] if t5.minus else e[1])(t5.ex[M.i5]); edge3 = (lambda e: e[1] if t3.minus else e[0])(t3.ex[M.i3])

    print("Reading the BAM (this can take a few minutes)...")
    join = {"rna": {}, "dna": {}}; joinlow = set(); split = collections.defaultdict(set); splitlow = set()
    pairs = collections.defaultdict(set); pairlow = set(); depth = [0, 0]; nread = nsplice = 0
    want5, want3 = ("right" if t5.minus else "left"), ("left" if t3.minus else "right")
    for w, (g, o, t, bp, near) in enumerate(((G5, G3, t5, pos5[1], (pos5[1], edge5)), (G3, G5, t3, pos3[1], (pos3[1], edge3)))):
        for r in B.fetch(rids[g[0]], max(1, g[1]-pad), g[2]+pad):
            if r.flag & 0x704: continue                  # unmapped, secondary, failed, duplicate
            ok = r.mapq >= MIN_MAPQ
            if not r.flag & 0x800:
                nread += 1; nsplice += any(x == "N" and n >= 50 for n, x in r.cig)
            if ok:
                q = r.pos
                for n, x in r.cig:
                    if x in "M=X" and q <= bp < q + n: depth[w] += 1
                    if x in "MDN=X": q += n
            if any(x == "S" for n, x in r.cig) and any(r.pos <= p + 200 and r.end >= p - 200 for p in near):
                s = r.seq; s = rc(s) if t.minus else s
                for kind, find, ref, j in look:
                    j = find(s)
                    if j is None: continue
                    if not ok: joinlow.add(r.name)
                    elif r.name not in join[kind] or len(s) > len(join[kind][r.name][0]): join[kind][r.name] = (s, j)
            for a in r.sa().split(";"):
                a = a.split(",")
                if len(a) < 5 or not inside(bare(a[0]), int(a[1]), o): continue
                mine = break_side(r.pos, r.cig)
                his = break_side(int(a[1]), [(int(n), x) for n, x in re.findall(r"(\d+)([MIDNSHP=X])", a[3])])
                if not (ok and int(a[4]) >= MIN_MAPQ): splitlow.add(r.name); continue
                split[(mine, his) if w == 0 else (his, mine)].add(r.name)
            if w == 0 and r.flag & 1 and not r.flag & 0x808 and r.mrid == rids[G3[0]] and inside(G3[0], r.mpos, G3):
                if not ok: pairlow.add(r.name)
                else: pairs[("right" if r.flag & 16 else "left", "right" if r.flag & 32 else "left")].add(r.name)
    rna = nread and nsplice / float(nread) > 0.03
    J = join["rna"]; D = join["dna"]
    seen_as = "RNA (%.0f%% of reads are spliced)" % (100.0*nsplice/nread) if rna else "DNA (almost no spliced reads)" if nread else "unknown (no reads found in these genes)"
    is_rna = mode == "RNA" if mode else bool(rna)
    say("Kind of data      : %s; the reads look like %s" % (mode + " (chosen)" if mode else "decided from the reads", seen_as))
    if mode and nread >= 200 and (mode == "RNA") != bool(rna): say("   WARNING: the reads do not look like %s. Check that the right kind of data was chosen." % mode)
    if is_rna and "intron" in (k5[1], k3[1]): say("   note: a breakpoint lies inside an intron. In RNA, a join normally lies at exon edges")
    if not is_rna and k5[1] == k3[1] == "edge": say("   note: both breakpoints are exactly at exon edges. This is typical of RNA; in DNA the true break is usually in an intron")
    say("Reads covering the breakpoints : %s %d, %s %d" % (g5, depth[0], g3, depth[1]))
    if min(depth) < 10: say("   note: few reads cover a breakpoint, so finding nothing proves little here")
    say("   (mapping quality %d or better, no duplicates; each fragment counted once)" % MIN_MAPQ)
    say(); say("1. READS THAT SHOW THE EXACT JOIN"); say("-" * 60)
    lines = ["%s exon %d | %s exon %d (exons joined) : %d fragments" % (g5, M.i5+1, g3, M.i3+1, len(J))]
    if len(look) > 1: lines.insert(0 if not is_rna else 1, "Break at the exact positions given : %d fragments" % len(D))
    for l in lines: say(l)
    say("(%d more with poor mapping, not counted)" % len(joinlow - set(J) - set(D)))
    def direction(a, b):
        flip = {"left": "right", "right": "left"}
        return "%s first, %s second" % (g5, g3) if (a, b) == (want5, want3) else "%s first, %s second" % (g3, g5) if (a, b) == (flip[want5], flip[want3]) else "does not join the genes head to tail"
    top = sorted(split.items(), key=lambda kv: (-len(kv[1]), kv[0])); alls = set().union(*split.values()) if split else set()
    say(); say("2. SPLIT READS BETWEEN THE TWO GENES, AT ANY POSITION"); say("-" * 60)
    say("Fragments found: %d   (%d more with poor mapping, not counted)" % (len(alls), len(splitlow - alls)))
    for ((p, s), (q, u)), names in top[:8]:
        say("  %4d fragments  chr%s:%d (%s %s)  joined to  chr%s:%d (%s %s)" % (len(names), G5[0], p, g5, t5.say(p), G3[0], q, g3, t3.say(q)))
        say("                  direction: " + direction(s, u))
    allp = set().union(*pairs.values()) if pairs else set()
    say(); say("3. READ PAIRS WITH ONE READ IN EACH GENE"); say("-" * 60)
    say("Fragments found: %d   (%d more with poor mapping, not counted)" % (len(allp), len(pairlow - allp)))
    for (a, b), names in sorted(pairs.items(), key=lambda kv: (-len(kv[1]), kv[0])): say("  %4d fragments  direction: %s" % (len(names), direction(a, b)))

    say(); say("4. VCF LINES THAT LINK THE TWO GENES"); say("-" * 60)
    if not vcf: say("No VCF given.")
    else:
        hits = 0
        with (gzip.open(vcf, "rt", errors="replace") if vcf.lower().endswith(".gz") else open(vcf, errors="replace")) as fh:
            for line in fh:
                if line[:1] == "#": continue
                c = line.rstrip("\r\n").split("\t")
                if len(c) < 8 or not c[1].isdigit(): continue
                ch, p = bare(c[0]), int(c[1])
                for here, there, name in ((G5, G3, g3), (G3, G5, g5)):
                    if not inside(ch, p, here): continue
                    ends = [(bare(x), int(y)) for x, y in re.findall(r"[\[\]]<?([^:\[\]<>]+)>?:(\d+)", c[4])]
                    if c[4].startswith("<") or "SVTYPE=" in c[7]:
                        m = re.search(r"(?:^|;)(?:CHR2|CHROM2)=([^;]+)", c[7]); c2 = bare(m.group(1)) if m else ch
                        ends += [(c2, int(x)) for x in re.findall(r"(?:^|;)(?:END|END2|POS2)=(\d+)", c[7])]
                    if any(inside(x, y, there) for x, y in ends) or name in re.split(r"[^\w.-]+|--?", c[7].upper()):
                        hits += 1
                        if hits <= 20:
                            say("  %s:%s  ID=%s  REF=%s  ALT=%s  QUAL=%s  FILTER=%s" % (c[0], c[1], c[2], c[3][:40], c[4][:80], c[5], c[6]))
                            say("      INFO: " + c[7][:400] + ("..." if len(c[7]) > 400 else ""))
                        break
        say("Lines found: %d" % hits)
        if not hits: say("  (a VCF that lists only small variants will not contain a fusion)")

    say(); say("5. PROTEIN"); say("-" * 60)
    say("Joined RNA: %d bases, join after base %d" % (len(M.rna), M.j))
    if M.frame is not None: say("Reading frame of %s: %s" % (g3, "KEPT (in frame)" if M.frame else "LOST (out of frame)"))
    if M.note: say(M.note)
    pred, stopped = M.translate(); p = pred
    src = "PREDICTED from the genome and gene files, not proof" if is_rna else "PREDICTED, assuming normal splicing of whole exons. DNA reads cannot prove this"
    if M.atg is not None and len(J) >= 2 and (is_rna or k5[1] == k3[1] == "inside"):
        full = list(M.rna); seen = collections.defaultdict(collections.Counter)
        for s, j in J.values():
            for i, x in enumerate(s): seen[M.j + i - j][x] += 1
        changed = 0
        for k in range(M.j - min(60, M.near[0]), M.j + min(60, M.near[1])):
            if seen[k]:
                x, n = seen[k].most_common(1)[0]
                if n >= 2 and n > 0.6 * sum(seen[k].values()) and x != "N": changed += x != full[k]; full[k] = x
        p, stopped = M.translate("".join(full))
        src = "built from the reads next to the join, and from the genome file elsewhere"
        say("Bases next to the join that differ from the genome file: %d" % changed)
        say("Same protein as predicted without the reads: " + ("yes" if p == pred else "NO, please check"))
    if p:
        cut = (M.j - M.atg) // 3; say("Source: " + src)
        say("Length: %d amino acids%s" % (len(p), "" if stopped else ", with no stop codon found"))
        if 0 < cut < len(p):
            say("%s part: 1-%d.  %s: %d-%d.  The | marks the join." % (g5, cut, g3 + " part" if M.frame else "After the join (not normal %s protein)" % g3 if M.frame is False else "After the join", cut+1, len(p))); q = p[:cut] + "|" + p[cut:]
        else: q = p
        say(">%s_exon%d-%s_exon%d %d aa" % (g5, M.i5+1, g3, M.i3+1, len(p)))
        for i in range(0, len(q), 60): say(q[i:i+60])
    if not want and len(c5) * len(c3) > 1:
        c = collections.Counter()
        for (a, x) in c5:
            for (b, y) in c3:
                if a.cds and b.cds and not a.cut and x[1] == k5[1] and y[1] == k3[1]:
                    m = Model(a, x, b, y, fa)
                    if m.ok: c["in frame" if m.frame else "out of frame" if m.frame is False else "other"] += 1
        if c: say("All transcript pairs that fit: " + ", ".join("%d %s" % (n, x) for x, n in c.most_common()))

    # the same prediction for every other well supported join found in part 2
    other = []
    for ((p, s), (q, u)), names in top:
        if (s, u) != (want5, want3) or len(names) < 2 or len(other) >= 8: continue
        if abs(p - pos5[1]) <= SNAP and abs(q - pos3[1]) <= SNAP: continue
        a, b = keep(t5, p, True), keep(t3, q, False)
        if not (a and b and a[0] and b[0]): continue
        m = Model(t5, a, t3, b, fa)
        if m.ok: other.append((len(names), p, q, m))
    if other:
        say(); say("6. PROTEIN FROM THE OTHER JOINS FOUND IN PART 2" if is_rna else "6. PROTEIN FROM THE BREAKS FOUND IN PART 2"); say("-" * 60)
        for n, p, q, m in other:
            x, end = m.translate(); same = m.i5 == M.i5 and m.i3 == M.i3 and m.rna == M.rna
            say("%d fragments, chr%s:%d | chr%s:%d" % (n, G5[0], p, G3[0], q))
            say("  %s exon %d | %s exon %d: %s" % (g5, m.i5+1, g3, m.i3+1, "in frame" if m.frame else "out of frame" if m.frame is False else m.note or "no frame"))
            if same: say("  Same joined exons and same protein as in part 5."); continue
            if not x: continue
            cut = (m.j - m.atg) // 3; x = x[:cut] + "|" + x[cut:] if 0 < cut < len(x) else x
            say("  >%s_exon%d-%s_exon%d %d aa%s" % (g5, m.i5+1, g3, m.i3+1, len(x.replace("|", "")), "" if end else ", no stop codon found"))
            for i in range(0, len(x), 60): say("  " + x[i:i+60])

    say(); say("SUMMARY"); say("-" * 60)
    n = len(J) if is_rna else len(D) if len(look) > 1 else len(J)
    if n >= 3: say("The exact join is supported by %d fragments." % n)
    elif n: say("The exact join is supported by only %d fragment(s), which is weak evidence." % n)
    else: say("No read shows the exact join.")
    if not is_rna and top and not n: say("See part 2: in DNA data the listed positions are the likely true breakpoints.")
    if is_rna and other: say("Other joins between the two genes were found. See part 6.")
    if is_rna and n < 3: say("Some RNA aligners save fusion reads in a separate file (for STAR, often named Chimeric.out), so check that too.")
    if not n and not alls and not allp:
        say("No split reads or read pairs link the two genes in this BAM.")
        say("Some aligners do not record split reads, so also look at both positions in IGV.")
    say("This is a research check, not a validated clinical test. Confirm by " + ("RT-PCR and Sanger sequencing." if is_rna else "RT-PCR or RNA sequencing."))
    with open(base + ".txt", "w", encoding="utf-8") as fh: fh.write("\n".join(out) + "\n")

    # ---------------- picture ----------------
    if (J and (is_rna or not D)) or not D: kind, ref, j, show = "rna", M.rna, M.j, J
    else: kind, ref, j, show = "dna", look[1][2], look[1][3], D
    W = 45; ref = " " * max(0, W - j) + ref[max(0, j-W):j+W]; ref += " " * (2*W - len(ref))
    rows = sorted(show.values(), key=lambda t: (-min(t[1], len(t[0]) - t[1]), t[1]))[:60]
    def cells(txt, base=None):
        h = ""
        for i, x in enumerate(txt):
            k = "a" if i < W else "b"
            if x == " ": k = "e"
            elif base and x != base[i]: k += " x"
            h += '<td class="%s%s">%s</td>' % (k, " j" if i == W else "", "&nbsp;" if x == " " else x)
        return h
    aa = ""
    if kind == "rna" and M.atg is not None and M.atg < j + W - 3:
        i = (M.atg - (j - W)) % 3 if M.atg < j - W else M.atg - (j - W); done = False
        if i: aa += '<td colspan="%d"></td>' % i
        full, hit = M.translate(); stopat = M.atg + 3*len(full) if hit else 10**9
        while i + 3 <= 2*W and "%s" % ref[i:i+3].strip():
            at = j - W + i; done = at > stopat
            aa += '<td colspan="3" class="aa">%s</td>' % ("" if done else "STOP" if at == stopat else CODE.get(ref[i:i+3], "X")); i += 3
    body = "".join("<tr>%s</tr>" % cells("".join(s[q-W+k] if 0 <= q-W+k < len(s) else " " for k in range(2*W)), ref) for s, q in rows)
    if not rows: body = '<tr><td colspan="%d" class="none">No read in this BAM shows this exact join. See the text below.</td></tr>' % (2*W)
    lab = ("exon %d" % (M.i5+1), "exon %d" % (M.i3+1)) if kind == "rna" else ("DNA, " + t5.say(pos5[1]), "DNA, " + t3.say(pos3[1]))
    at = (edge5 if k5[1] != "inside" or M.mixed else pos5[1], edge3 if k3[1] != "inside" or M.mixed else pos3[1]) if kind == "rna" else (pos5[1], pos3[1])
    doc = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>@T fusion reads</title><style>
body{font:15px Arial,sans-serif;margin:24px;color:#222;background:#fff}h1{font-size:20px}h2{font-size:16px;margin-top:28px}
.wrap{overflow-x:auto}table{border-collapse:collapse;font:bold 12px Consolas,Menlo,monospace}td{padding:1px 0;width:12px;min-width:12px;text-align:center}
.a{color:#0b5c94;background:#e3eff7}.b{color:#a03e00;background:#fbeadf}.x{background:#222;color:#fff}.j{border-left:3px solid #000}
.h td{font:bold 14px Arial,sans-serif;padding:4px 8px}.l{text-align:right;color:#0b5c94}.r{text-align:left;color:#a03e00;border-left:3px solid #000}
.aa{border-top:1px solid #777;color:#222}.none{padding:16px;font:15px Arial,sans-serif;text-align:left}pre{font:13px Consolas,Menlo,monospace;white-space:pre-wrap}
@media print{body{-webkit-print-color-adjust:exact;print-color-adjust:exact}@page{size:landscape}}</style></head><body>
<h1>@T fusion: reads across the join</h1><p>Supporting fragments: @N@M. Mismatches to the reference are shown in black.</p><div class="wrap"><table>
<tr class="h"><td colspan="45" class="l">@A ENDS (@a)<br>chr@p</td><td colspan="45" class="r">@B STARTS (@b)<br>chr@q</td></tr>
<tr>@R</tr><tr>@P</tr><tr><td colspan="90" style="height:10px"></td></tr>@Y</table></div>
<h2>Full result</h2><pre>@O</pre></body></html>"""
    fill = {"T": html.escape(title), "N": str(len(show)), "M": " (first %d drawn)" % len(rows) if len(show) > len(rows) else "", "A": html.escape(g5), "B": html.escape(g3),
            "a": lab[0], "b": lab[1], "p": "%s:%d" % (pos5[0], at[0]), "q": "%s:%d" % (pos3[0], at[1]), "R": cells(ref), "P": aa, "Y": body,
            "O": html.escape("\n".join(out))}
    doc = re.sub(r"@([A-Za-z])(?![a-z])", lambda m: fill.get(m.group(1), m.group(0)), doc)
    with open(base + ".html", "w", encoding="utf-8") as fh: fh.write(doc)
    print("\nSaved: %s.txt and %s.html" % (base, base))

def main():
    if any(a in ("-h", "--help") for a in sys.argv[1:]): print(__doc__); return
    bam, vcf, fasta, gtf, lst = files(); mode = data_kind()
    bai = next((x for x in (bam + ".bai", bam[:-4] + ".bai") if os.path.exists(x)), None)
    if not bai: stop("no BAI file found next to the BAM (expected %s.bai)." % bam)
    todo = fusion_lines(lst); fa = Fasta(fasta); B = Bam(bam, bai)
    print("Reading the gene file (about a minute)...")
    txs = read_gtf(gtf, {g for f in todo for g in (f[0], f[2])})
    for n, f in enumerate(todo, 1): check(n, f, B, fa, txs, vcf, mode)
    print("\nDone. Results are in %s" % os.getcwd()); finish()

if __name__ == "__main__": main()
