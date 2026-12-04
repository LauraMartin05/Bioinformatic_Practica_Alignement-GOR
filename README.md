# Protein alignment and GOR secondary structure prediction

Two bioinformatics tools written in Java, each with a Python CGI web interface:

- **Alignment:** pairwise protein sequence alignment with Gotoh (affine gap costs) or Needleman-Wunsch / Smith-Waterman (linear gap costs), in global, local and freeshift mode.
- **GOR:** secondary structure prediction (helix, sheet, coil) with GOR I, III and IV. It can also predict from multiple alignments (GOR V), train new models and validate predictions with Q3 and SOV scores.

This was a group project for the bioinformatics programming lab (ProPra) at LMU/TUM Munich.

**Contents:** [Contributors](#contributors) · [Folders](#folders) · [Setup](#setup) · [Alignment](#alignment) · [GOR](#gor) · [Results](#results) · [Web interface](#web-interface)

## Contributors

- **Alignment:** Laura Martin, Toan David Huynh Ngoc
- **GOR:** Daniel Bernardi, Lucas Nassonov
- **Read-me and transfer from gitlab to github:** Daniel Bernardi

## Folders

| Folder | Contents |
|---|---|
| `alignment/src` | Java source for alignment, alignment validation and the benchmark |
| `alignment/web` | CGI and plot scripts |
| `alignment/matrices` | Substitution matrices: BLOSUM62, PAM250, Dayhoff and Blake-Cohen |
| `alignment/benchmark` | Runtime comparison: dynamic programming and recursion |
| `gor/src/predict` | Java source for prediction (GOR I, III, IV and V) |
| `gor/src/train` | Java source for training (GOR I, III and IV) |
| `gor/src/validate` | Java source for validation (Q3 and SOV) |
| `gor/web` | CGI and supporting scripts |
| `gor/models` | Models trained on the CB513 dataset |
| `gor/results` | Result plots |
| `gor/tools` | Script that exports PDB IDs from the course database |

## Setup

You need:

- JDK 17 or newer
- Python 3, only for the web interface and plots: `pip install -r requirements.txt`

The built programs are not included. Create them first:

```bash
./build.sh
```

This compiles the source and writes five programs to `jars/`:

| Program | Purpose |
|---|---|
| `alignment.jar` | Align protein sequences |
| `validateAli.jar` | Compare alignments with reference alignments |
| `predict.jar` | Predict secondary structure |
| `train.jar` | Train a GOR model |
| `validateGor.jar` | Compare predictions with known structures |

## Alignment

### Align sequences

```bash
java -jar jars/alignment.jar --pairs pairs.txt --seqlib seqlib.txt \
  -m alignment/matrices/blosum62.mat --mode global --format ali
```

| Option | Explanation |
|---|---|
| `--pairs <file>` | Pairs to align, one per line: `id1 id2` |
| `--seqlib <file>` | Sequences, one per line: `id:SEQUENCE` |
| `-m <file>` | Substitution matrix |
| `--mode` | `global`, `local` or `freeshift` (gaps at the ends are free) |
| `--format` | `scores`, `ali` (score and alignment) or `html` |
| `--go <n>` | Gap open cost, default -12 |
| `--ge <n>` | Gap extend cost, default -1 |
| `--nw` | Use linear gap costs. Each gap position costs `--ge`, and `--go` is ignored |
| `--ss` | Also score secondary structure (see below) |
| `--dpmatrices <folder>` | Write the scoring matrix, traceback path and fixed-point scores to an existing folder. Only works with `--format html` |
| `--check` | Recalculate each score and only print alignments that don't match. Only reliable for global alignments without `--nw` and `--ss` |

With affine costs, a gap of length *n* costs `go + n * ge`.

Example `pairs.txt`:

```
protA protB
```

Example `seqlib.txt`:

```
protA:MKVLAAGIVGLLLAQWERTY
protB:MKVLAGIVGLAQWERSY
```

With `--ss`, the sequence file also needs the secondary structure (`H` helix, `E` sheet, `C` coil):

```
>protA
AS MKVLAAGIV
SS CCHHHHHCC
>protB
AS MKVAGIV
SS CCHHHCC
```

### Validate alignments

```bash
java -jar jars/validateAli.jar -f alignments.txt
```

Each entry has a header, the two lines of the alignment to check and the two lines of the reference alignment:

```
>protA protB
protA: MKVLAAGIV
protB: MKV--AGIV
protA: MKVLAAGIV
protB: MKVA--GIV
```

The program prints each entry with five values after the header: sensitivity, specificity, coverage, mean shift error and inverse mean shift error.

### Benchmark

The benchmark compares the runtime of dynamic programming with a plain recursion. It writes `res_benchmark.csv`, which the Python script turns into a plot:

```bash
java -cp jars/alignment.jar benchmarking alignment/matrices/blosum62.mat
python3 alignment/benchmark/benchmark.py
```

## GOR

GOR predicts whether each residue is in a helix (`H`), sheet (`E`) or coil (`C`). It looks at a window of 17 residues: the residue itself and 8 neighbours on each side.

| Version | What it uses |
|---|---|
| GOR I | Each residue in the window on its own |
| GOR III | Each residue in the window together with the central residue |
| GOR IV | Pairs of residues in the window together with the central residue |
| GOR V | One of the models above, with the scores summed over related sequences from a multiple alignment |

### Predict

```bash
java -jar jars/predict.jar --model gor/models/gor4_cb513_model.txt \
  --seq input.fasta --format txt > prediction.txt
```

| Option | Meaning |
|---|---|
| `--model <file>` | Trained model. The GOR version is detected from the file |
| `--seq <file>` | Sequences in FASTA format |
| `--maf <folder>` | Use multiple alignments (GOR V) instead of `--seq` |
| `--format` | `txt` or `html` |
| `--probabilities` | Also print a score from 0 to 9 for helix, sheet and coil (`PH`, `PE`, `PC`) |

The output looks like this:

```
>id
AS MKVLAAGIV
SS CCHHHHHCC
```

For `--maf`, the folder needs one `.aln` file per protein. Related sequences start with a number and must be as long as the `AS` line, with `-` for gaps. Don't leave empty lines in the file.

```
>id
AS MKVLAAGIV
SS CCHHHHHCC
0 MKVLSAGIV
1 MK--AAGLV
```

### Train

```bash
java -jar jars/train.jar --db seclib.txt --method gor3 --model my_model.txt
```

`--method` is `gor1`, `gor3` or `gor4`. The training file has the same `>id`, `AS`, `SS` format as the prediction output. Residues less than 8 positions from either end of a protein are not used as the centre of a window.

### Validate

```bash
java -jar jars/validateGor.jar -p prediction.txt -r reference.txt -d details.txt
```

Both input files use the `>id`, `AS`, `SS` format, and proteins are matched by their ID. The first and last 8 residues are ignored, so proteins with 16 or fewer residues are skipped.

`details.txt` contains the scores for each protein. The summary is printed as 20 numbers, one per line:

1. Number of proteins, mean length, total length, number of predicted positions
2. Mean and standard deviation of Q3, then of SOV
3. Mean and standard deviation of Q3 for coil, sheet and helix
4. Mean and standard deviation of SOV for coil, sheet and helix

Q3 is the percentage of correctly predicted residues. SOV measures how well whole segments overlap.

## Results

### Dataset

The models were trained on CB513, a dataset of 513 proteins. Coil is the most common class and sheet the rarest. The counts only include residues that were used as the centre of a training window.

![Number of coil, strand and helix residues in the training data](gor/results/513counts.png)

### GOR IV and PSIPRED

In a 5-fold cross-validation on CB513, GOR IV reached a Q3 of about 57% and an SOV of about 38%. PSIPRED, a method based on neural networks, reached about 80% and 78%. GOR IV is best at predicting coil and weakest for sheets.

![Q3 and SOV scores of GOR IV and PSIPRED](gor/results/Gor_psipred.png)

### Alignment runtime

The runtime of the plain recursion grows exponentially with the sequence length, while dynamic programming stays fast.

![Runtime of recursion and dynamic programming](alignment/benchmark/benchmark.png)

## Web interface

There are two CGI scripts. They create the pages when a web server runs them, so they can't be opened directly in a browser.

| Script | Features |
|---|---|
| `alignment/web/Alignment_CGI.py` | Align typed or uploaded sequences, search by PDB ID, show the traceback path and fixed-point plot |
| `gor/web/Test.py` | Create a training file from PDB entries, train, predict, smooth predictions, validate, run a k-fold cross-validation and show a protein in 3D |

The web server has to run CGI scripts from their own folder and be able to write to `alignment/web` and `gor/web`. Run `./build.sh` first.

- **PDB ID search on the alignment page** needs the course's MySQL database, which is not included. Its password is read from the environment variable `BIOPRAKT_DB_PASSWORD`.
- **The 3D view on the GOR page** needs [JSmol](https://jmol.sourceforge.net/) in `gor/web/jsmol`.
- **Creating a training file and the 3D view** download structures from the [RCSB PDB](https://www.rcsb.org/).

These pages were written for a course. And this Readme was added retrospectively with the assistance of AI.
