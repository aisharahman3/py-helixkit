COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CODONS = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

def gc(seq):
    seq = seq.upper()
    return 100.0 * (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0

def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]

def transcribe(seq):
    return seq.upper().replace("T", "U")

def translate(seq, to_stop=True):
    seq = seq.upper().replace("U", "T")
    aa = []
    for i in range(0, len(seq) - 2, 3):
        c = CODONS.get(seq[i:i + 3], "X")
        if c == "*" and to_stop:
            break
        aa.append(c)
    return "".join(aa)

def six_frame_translation(seq):
    seq = seq.upper()
    rc = revcomp(seq)
    out = {}
    for off in (0, 1, 2):
        out["+%d" % (off + 1)] = translate(seq[off:], to_stop=False)
        out["-%d" % (off + 1)] = translate(rc[off:], to_stop=False)
    return out

def find_orfs(seq, min_aa=1):
    """Return (start, end, protein) for every ATG..stop ORF on the + strand."""
    seq = seq.upper()
    orfs = []
    for off in (0, 1, 2):
        i = off
        while i < len(seq) - 2:
            if seq[i:i + 3] == "ATG":
                j = i
                while j < len(seq) - 2:
                    cod = seq[j:j + 3]
                    if CODONS.get(cod) == "*":
                        prot = translate(seq[i:j + 3])
                        if len(prot) >= min_aa:
                            orfs.append((i, j + 3, prot))
                        break
                    j += 3
            i += 3
    return orfs

def read_fasta(text):
    records, name, buf = {}, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(buf)
            name, buf = line[1:].strip().split()[0], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        records[name] = "".join(buf)
    return records
