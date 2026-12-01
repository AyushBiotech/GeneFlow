Markdown

# GeneFlow

A command-line DNA analysis tool written in pure Python (no Biopython). It reads DNA from a FASTA or plain-text file, finds open reading frames (ORFs) on **both strands**, optionally filters out nested ORFs, and translates each ORF into a protein with an estimated molecular weight.

I validated the ORF finder against NCBI ORFfinder: on the complete genome of Enterobacteria phage T7 (39,937 bp), every ORF matched exactly (see [Validation](#validation)).

## Features

- Reads input from a file (`.txt`, `.fasta`, `.fa`) or from pasted text
- Handles multi-record FASTA files and plain sequences without headers
- Checks that each sequence contains only A, T, G and C
- Reports sequence length, base counts, and AT / GC percentage
- Finds ORFs (ATG start, TAA / TAG / TGA stop) on the forward and reverse strands
- Option to include or exclude nested ORFs, using the same rule as NCBI ORFfinder (an ORF fully inside a longer ORF, on either strand, counts as nested)
- Reports each ORF with strand, start, stop and length
- Transcribes each ORF to mRNA, translates it (standard genetic code) and estimates the protein's molecular weight
- Saves the full analysis to a timestamped text report

## Requirements

- Python 3 (uses only the standard library: `os` and `datetime`)

## How to run

```bash
python geneflow.py
```

The program then asks you, in order:

1. **Input method:** a file, or typed / pasted DNA
2. **For a file:** your operating system, a folder path (relative to your home folder, or to `/storage/emulated/0` on Android), then a file from the list
3. **Minimum ORF length** in nucleotides, not counting the stop codon (see [Validation](#validation))
4. **Include nested ORFs?** `Yes` shows all ORFs, `No` removes nested ones

The T7 phage genome used for validation (`Enterobacteria.fasta`, accession NC_001604.1) is included for trying it out.

## Example

Input: `ATGATGAAATAA`, minimum length 0

```text
• This is ORF No. : 1
• It is present on Forward(+) strand
• This ORF Starts from : 1
• This ORF Ends at : 12
• Length of this ORF is : 12
• The Transcribed mRNA sequence is : AUGAUGAAAUAA
• The Translated Protein is : Met-Met-Lys
• The number of amino acid present in the protein is : 3
• The molecular weight of the protein is : [408.59 Da]
```

The second ATG sits in the same reading frame as the first, so it is not reported as a separate ORF.

### Coordinates

All positions are 1-based and refer to the **original** sequence. Reverse-strand ORFs are reported the way NCBI does it: start is the higher number and stop is the lower number (for example `49607` to `48873`).

## Validation

I compared GeneFlow's output with NCBI ORFfinder on one sequence:

- **Sequence:** Enterobacteria phage T7, complete genome (NC_001604.1), 39,937 bp
- **Settings:** minimum ORF length 150, standard genetic code (1), ATG-only start codon, both strands
- **Comparison:** start, stop and length of every ORF

| NCBI "Ignore nested ORFs" | NCBI ORFs | GeneFlow ORFs | Matched |
|---|---:|---:|---|
| Off (nested ORFs shown) | 115 (63 plus, 52 minus) | 115 | 115 of 115 |
| On (nested ORFs ignored) | 61 | 61 | 61 of 61 |

Two details I found while comparing:

- **Nested ORFs can sit on the opposite strand.** Many of the ORFs removed by "ignore nested" are fully contained in an ORF on the other strand, so the filter has to compare ORFs across both strands.
- **The minimum length does not count the stop codon.** At a minimum of 150, NCBI's shortest ORF was 153 nt including its stop codon, so GeneFlow measures the minimum without the stop codon too. Reported lengths still include the stop codon, as they do in NCBI's table.

**Scope of this claim:** it covers two sequences(I only gave one in the repo) and the settings above. I have not yet compared other sequences or other NCBI settings.

## Known limitations

- ORFs that run off the end of the sequence without a stop codon (partial ORFs, which NCBI can report) are not reported
- Only A, T, G and C are accepted. A record containing any other character (including `N`) is skipped entirely
- Only the standard genetic code and the ATG start codon are supported
- Two FASTA records with the same header overwrite each other
- Pasted input is read as a single line. Use file input for multi-line sequences
- The molecular weight is estimated from average amino acid residue masses plus one water molecule

## Possible future work

- Automated tests and a split into modules
- Compare more sequences and NCBI settings (other genetic codes, alternative start codons, partial ORFs)
- CSV / FASTA export and a command-line interface

## Notes

Built as a learning project. I used AI assistance for code review and debugging, and I wrote and tested the code myself.


## Author
AyushBiotech
