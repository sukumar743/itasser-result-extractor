# I-TASSER Result Extractor

A command-line script that reads saved [I-TASSER](https://zhanggroup.org/I-TASSER/) server result pages (`.html` / `.htm`) and collects the reported data into a single Excel workbook, one sheet per section.

## Output sheets

| Sheet | Contents |
|---|---|
| `Summary` | One row per job: sequence, length, model 1 C-score, estimated TM-score and RMSD, counts of rows found in each section |
| `Models` | C-score of models 1-5; estimated TM-score and RMSD (reported for model 1) |
| `Templates` | Top threading templates: Iden1, Iden2, Cov, Norm. Z-score, threading program |
| `Structural_analogs` | Top PDB structural analogs: TM-score, RMSD, IDEN, Cov |
| `Ligand_binding` | COACH ligand-binding site predictions |
| `EC_prediction` | COFACTOR enzyme commission predictions |
| `GO_templates` | Homologous GO templates and their GO terms |
| `GO_consensus` | Consensus GO terms (MF / BP / CC) with GO-Score |
| `Sec_structure` | Per-residue secondary structure, confidence and solvent accessibility |

Missing values are left blank. Tables are reported exactly as found on the page, even when they have fewer rows than the page header states.

## Requirements

- Python 3.8+
- pandas, beautifulsoup4, openpyxl

```bash
pip install -r requirements.txt
```

## Usage

1. In your browser, save each I-TASSER result page as **Webpage, HTML only** (or complete) into one folder.
2. Run:

```bash
python extract_itasser_data.py -i path/to/html_folder -o results.xlsx
```

| Option | Description | Default |
|---|---|---|
| `-i`, `--input` | Folder containing the saved result pages | current folder |
| `-o`, `--output` | Output Excel file | `iTASSER_thesis_data.xlsx` |
| `--recursive` | Also search sub-folders | off |

Files that are not I-TASSER result pages are skipped. For each processed file the script prints which sections, if any, had no data.

## Notes and limitations

- C-score, TM-score and RMSD are **estimates** produced by I-TASSER. They are not experimental validation.
- The parser depends on the text layout of the I-TASSER result page. If the server changes its layout, some sections may come back empty.
- Always spot-check a few values in the workbook against the original page.
- This tool is not affiliated with the Zhang Lab or the I-TASSER server.

## Citing I-TASSER

If you use I-TASSER results in published work, cite the original method papers, for example:

- Roy A, Kucukural A, Zhang Y. I-TASSER: a unified platform for automated protein structure and function prediction. *Nature Protocols* 2010;5:725-738.
- Yang J, Yan R, Roy A, Xu D, Poisson J, Zhang Y. The I-TASSER Suite: protein structure and function prediction. *Nature Methods* 2015;12:7-8.

Check the I-TASSER website for the current recommended citations.

## License

MIT. See [LICENSE](LICENSE).
