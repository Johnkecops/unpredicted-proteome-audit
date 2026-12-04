# Structural-Biology: Unpredicted Proteome Audit and Sequence-Architecture Codebase

Reproducible bioinformatics pipeline, processed datasets, static figures, interactive HTML5 architecture explorers, and ChemRxiv-ready IMRAD manuscript analyzing five verified proteins with zero experimental 3D structures in RCSB PDB and zero full-length predictions across AlphaFold DB v6, SWISS-MODEL, and standalone folding programs.

## Targets Audited

1. **PKZILLA-1 giant polyketide synthase** (*Prymnesium parvum*, UniProt `A0AB34IYJ6`; 45,212 aa, 4.76 MDa)
2. **Giant 33-pass transmembrane epibiotic protein** (*Candidatus* Velamenicoccus archaeovorus, UniProt `A0A410P257`; 39,677 aa, 4.38 MDa)
3. **Aggregate spidroin 1 wet-glue glycoprotein (`AgSp1`)** (*Argiope trifasciata*, UniProt `A0A514KHK2`; 14,089 aa, 1.38 MDa unglycosylated core)
4. **Hyper-selenocysteine Selenoprotein P** (*Acinonyx jubatus*, UniProt `A0A6I9ZNU3`, 391 aa, 15 `U` residues; compared against *Elliptio complanata* 132-Sec SelenoP)
5. **Poly-asparagine prion-repeat / LRR protein `PFE0570w`** (*Plasmodium falciparum* 3D7, UniProt `Q8I3Z1`; 10,061 aa, 1.19 MDa, Reviewed Swiss-Prot)

## Repository Layout

```text
unpredicted-proteome-audit/
├── README.md
├── top5_unpredicted_proteins_report.md
├── .gitignore
├── .licenses/                     # Database license notices (UniProt, AFDB, PDB, InterPro, PubMed)
├── artifacts/                     # Five interactive HTML5 Canvas architecture visualizers
├── figures/                       # Six 220-DPI static PNG figures (fig0..fig5)
├── data/
│   └── processed/                 # Clean JSON feature tables, verified 28-ref BibTeX, manuscript JSON
├── environments/
│   └── requirements.txt
├── scripts/
│   ├── 01_verify_unpredicted_targets.py
│   ├── 02_extract_biophysical_profiles.py
│   ├── 03_generate_figures.py
│   └── vendors/                   # Cloned API helper scripts used in this session
└── tests/
    └── test_pipeline.py
```

## Reproduction Steps

Install Python dependencies (`uv` or `pip`):

```bash
pip install -r environments/requirements.txt
```

Run the pipeline stages sequentially (stages 01 and 02 query live public REST APIs; stage 03 and `tests/test_pipeline.py` run completely offline from `data/processed/`):

```bash
python3 scripts/01_verify_unpredicted_targets.py
python3 scripts/02_extract_biophysical_profiles.py
python3 scripts/03_generate_figures.py
python3 tests/test_pipeline.py
```

## Database Licenses and Third-Party Scripts

- **UniProtKB**: https://www.uniprot.org/help/license
- **AlphaFold Protein Structure Database**: https://alphafold.ebi.ac.uk/
- **RCSB PDB**: https://www.rcsb.org/pages/usage-policy
- **InterPro / EMBL-EBI**: https://www.ebi.ac.uk/interpro/
- **PubMed / NCBI**: https://pubmed.ncbi.nlm.nih.gov/disclaimer/
- Cloned helper scripts under `scripts/vendors/` originate from the Antigravity structural-biology / scientific-literature plugins, `jusi-aalto/crossref`, and `K-Dense-AI/claude-scientific-skills` (MIT License).

## Disclaimer

AI Assistance Disclaimer: This codebase was developed with the assistance of Google Antigravity. While the AI provided code generation, debugging, and structural support, the human developer maintains full responsibility for reviewing, testing, and maintaining all content and functionality
