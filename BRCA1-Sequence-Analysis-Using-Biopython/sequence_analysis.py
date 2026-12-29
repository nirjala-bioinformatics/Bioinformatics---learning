
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from collections import Counter


# 1. Read FASTA file

record = SeqIO.read("sequence.fasta", "fasta")
sequence = record.seq

print("\n===== SEQUENCE INFORMATION =====")
print("Sequence ID:", record.id)
print("Description:", record.description)
print("Sequence:", sequence)


# 2. Sequence length

length = len(sequence)

print("\n===== SEQUENCE LENGTH =====")
print("Total sequence length:", length, "bp")


# 3. Nucleotide counts

sequence_string = str(sequence).upper()
counts = Counter(sequence_string)

A = counts["A"]
T = counts["T"]
G = counts["G"]
C = counts["C"]

print("\n===== NUCLEOTIDE COUNTS =====")
print("A:", A)
print("T:", T)
print("G:", G)
print("C:", C)

ambiguous = length - (A + T + G + C)
print("Other/ambiguous bases:", ambiguous)


# 4. Nucleotide percentages

print("\n===== NUCLEOTIDE PERCENTAGES =====")

if length > 0:
    print("A percentage:", round(A / length * 100, 2), "%")
    print("T percentage:", round(T / length * 100, 2), "%")
    print("G percentage:", round(G / length * 100, 2), "%")
    print("C percentage:", round(C / length * 100, 2), "%")


# 5. GC content

if length > 0:
    gc_content = (G + C) / length * 100
    print("\n===== GC CONTENT =====")
    print("GC Content:", round(gc_content, 2), "%")


# 6. Complement

complement = sequence.complement()

print("\n===== COMPLEMENT =====")
print(complement)

# 7. Reverse complement


reverse_complement = sequence.reverse_complement()

print("\n===== REVERSE COMPLEMENT =====")
print(reverse_complement)


# 8. Transcription


rna_sequence = sequence.transcribe()

print("\n===== RNA TRANSCRIPTION =====")
print(rna_sequence)


# 9. Translation

# Translation
complete_length = (len(sequence) // 3) * 3

coding_sequence = sequence[:complete_length]

protein_sequence = coding_sequence.translate()

print("\n===== PROTEIN TRANSLATION =====")
print("Translation length:", len(protein_sequence))
print("Protein sequence:", protein_sequence)



# ==================================
# 10. Save analysis results
# ==================================

with open("analysis_results.txt", "w") as file:

    file.write("BRCA1 PARTIAL CDS ANALYSIS\n")
    file.write("=========================\n\n")

    file.write(f"Sequence ID: {record.id}\n")
    file.write(f"Description: {record.description}\n")
    file.write(f"Sequence length: {length} bp\n\n")

    file.write(f"A count: {A}\n")
    file.write(f"T count: {T}\n")
    file.write(f"G count: {G}\n")
    file.write(f"C count: {C}\n")
    file.write(f"Ambiguous bases: {ambiguous}\n")

    if length > 0:
        file.write(f"GC Content: {gc_content:.2f}%\n")

# ==================================
# 11. Save derived sequences
# ==================================

derived_records = [
    SeqRecord(sequence, id="BRCA1_original", description="Partial CDS"),
    SeqRecord(complement, id="BRCA1_complement", description="Complement"),
    SeqRecord(reverse_complement, id="BRCA1_reverse_complement", description="Reverse complement"),
    SeqRecord(rna_sequence, id="BRCA1_RNA", description="Transcribed RNA"),
    SeqRecord(protein_sequence, id="BRCA1_protein_translation", description="Translated sequence")
]

SeqIO.write(derived_records, "derived_sequences.fasta", "fasta")

print("\n===== PROJECT COMPLETED =====")
print("Analysis saved in analysis_results.txt")
print("Derived sequences saved in derived_sequences.fasta")
