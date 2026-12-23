# Claude Conjectures — Community Prior Art & GitHub Ecosystem (2026-12-21)

*Standing on shoulders: live inventory of independent GitHub repos, leaderboards, and researchers auditing Anthropic's 270 Claude Conjectures.*

## 1. Major Multi-Conjecture Audit Hubs & Leaderboards
- **Sergei Kosakovsky Pond (`@sergeilkp`, HyPhy / Temple Univ.) — EvoMeter (45 audited):**  
  https://spond.github.io/CV.js/blog/2026-12-18-claude-conjectures-scorecard.html  
  45 completed audits (`23` Certified Fresh `>=85%`, `12` Fresh, `6` Mixed, `4` Splat, `0` Naive Passes).
- **`jedhubbsBCH/claude-conjectures-audit` (46 audited — genetics & human biology):**  
  https://github.com/jedhubbsBCH/claude-conjectures-audit  
  Independent primary-data & primary-literature audit of 46 conjectures.
- **`alexcritschristoph/claude_conjecture_checking` (metagenomics/viromics researcher, active today):**  
  https://github.com/alexcritschristoph/claude_conjecture_checking
- **`StephenGoldstein/claude-conjectures` (virologist):**  
  https://github.com/StephenGoldstein/claude-conjectures  
  Computational stress tests of Anthropic Claude Conjectures.
- **`LBD-Literature-Based-Discovery/conjecture-lab`:**  
  https://github.com/LBD-Literature-Based-Discovery/conjecture-lab  
  Open AI4Science workbench & 1,620-micro-task network for auditing all 270 conjectures.
- **`CrimsonZC/conjectures-audit`:**  
  https://github.com/CrimsonZC/conjectures-audit  
  Independent computational falsification & prior-art audit of 5 enzymology/protein-domain hypotheses.
- **`@bio_chronicler` (270-conjecture cost/timeline/impact scorer on X):**  
  https://x.com/bio_chronicler/status/2134756048246284718
- **`@CliffHJiang` (12-conjecture symmetric null controls on X):**  
  https://x.com/CliffHJiang/status/2134319433221038127

## 2. Structured Catalog & Accession Archives
- **`xubocheng/claude-conjectures`:**  
  https://github.com/xubocheng/claude-conjectures  
  Full 270-conjecture archive with **10,962 public database accessions** (CSV/JSONL/Parquet).
- **`adit-chandra/claude-conjectures`:**  
  https://github.com/adit-chandra/claude-conjectures  
  Offline searchable catalog for AI agents and readers.

## 3. Targeted Single-Conjecture Audits (Cross-Check Targets)
- **#24** (*kinetoplastid guide RNA*): https://github.com/KitaKen1/note-claude-conjectures-24-figure-5b (independently flags conventional RNA editing!)
- **#25** (*LINC03112*): https://github.com/shubh24/genome-gazing-LINC03112 (updated today!)
- **#99** (*G-skip*): https://github.com/KitaKen1/note-claude-conjectures-99-g-skip
- **#152, #158, #199, #235** (`kamenlevi`):
  - https://github.com/kamenlevi/claude-conjecture-152
  - https://github.com/kamenlevi/claude-conjecture-158
  - https://github.com/kamenlevi/claude-conjecture-199
  - https://github.com/kamenlevi/claude-conjecture-235
- **#188** (Zenodo DOI `10.5281/zenodo.25387903`): https://github.com/akatsukiwork0320/claude-conjecture-188-v3-repro
- **#233** (*human sleep slow-wave MRI phase*): https://github.com/GodSpeed313/cc233-replication & https://github.com/Adrianolima01/sleep-phase-233
- **#275** (*sterol synthesis U32*): https://github.com/conjecture-commons/genome-gazing-275
- **#281** (*human sarcalumenin SRL*): https://github.com/his-slowlife/thale-srl-conjecture-281
- **#290** (*MC38 cancer cell line*): https://github.com/Rahul-Gonal/MC38-Check

- **`soleilwizman/rpl37-rnasel` (Soleil Wizman, `@soleilavawizman`):** Built directly on Conjecture `#26` (`RPL37` RNase L religation), screening 2.42B Ribo-seq + 32.4M direct-RNA + 2.05B RNA-seq reads across Karasik et al. and Liu et al. (HeLa) to identify a third RNase L-dependent deletion (`RPL37 Δ29`, 69× enriched, 0 in RNase L KO).

---

## Independent Community Audits & Prior-Art Sweep (Updated 2026-12-23)

Automated sweep across GitHub, Zenodo, and OpenAlex (2026-12-23) identifying independent computational checks and primary-data audits of Anthropic's Claude Conjectures catalog:

| Author / Group | Scope | Artifact / DOI / Repo |
|---|---|---|
| **Jed L. Hubbs** | Independent primary-data audit of 46 Claude Conjectures | https://doi.org/10.5281/zenodo.25456726 |
| **Kamen Petrov Levi** | Multi-conjecture computational checks (`c/152`, `c/158`, `c/199`, `c/312`, POLE1/CTF18-RFC) | https://doi.org/10.5281/zenodo.25504494 · https://doi.org/10.5281/zenodo.25461916 · https://doi.org/10.5281/zenodo.25463414 · https://doi.org/10.5281/zenodo.25453272 |
| **ai4curation (`ai-gene-review`)** | Curated gene-review tracking of Claude Conjectures | https://github.com/ai4curation/ai-gene-review/blob/main/projects/CLAUDE_CONJECTURES.md |
| **Stephen Goldstein** | Independent conjecture verification queue & audits | https://github.com/StephenGoldstein/claude-conjectures |
| **Hanyu Jiang & Xiao (Michael) Yue** | Independent raw-data verification & methodological boundary notes | https://doi.org/10.5281/zenodo.25415476 |
| **Andrew Robinson** | Independent verifications of 16 Claude Conjectures (Catalog I) | https://doi.org/10.5281/zenodo.25368024 |
| **Hengrui Liu** | 270 Claude Conjectures → 8 questions for cancer genetics | OpenAlex (2026-12-22) |
| **Yanfeng Liu** | Frozen claim–evidence audit materials | https://doi.org/10.5281/zenodo.25467103 |
| **Cristian Ruvalcaba (Saluca Team)** | Metadata measurement of Anthropic's Claude Conjectures | https://doi.org/10.5281/zenodo.25407498 |
| **Chen Zha (`CrimsonZC`)** | Batch-1 independent computational & prior-art audit | https://doi.org/10.5281/zenodo.25403320 |
| **Scott Privette** | MC38 literature, cell-bank & marker audit (`c/290`) | https://doi.org/10.5281/zenodo.25417871 |
| **Steeven Frosio Roncalli** | Multichannel MC38 RNA profile audit (`c/290`) | https://doi.org/10.5281/zenodo.25498080 |
| **Bassem Abi-Farah** | Bulge-helix-bulge splicing test (`c/29`) | OpenAlex (2026-12-19) |
| **Vansh Jain (`vanshjain-88`)** | Independent check of `c/229` | https://doi.org/10.5281/zenodo.25376308 |
| **KitaKen1** | Four targeted audit notes (`c/23`, `c/24`, `c/60`, `c/99`) | https://github.com/KitaKen1/note-claude-conjectures-99-g-skip |
| **by-wagner / JayLeeCreates / ww20hust** | Single-conjecture checks (`c/264`, `c/281`) & companion tool | https://github.com/by-wagner/claude-conjecture-264 · https://github.com/JayLeeCreates/Claude-Conjecture-281-SRL · https://github.com/ww20hust/genome-gazing-companion |

### Collaborator & Reach Scorecard (Updated 2026-12-23 · GitHub + Zenodo + X)

| Candidate | Proof of Work | X Followers | Top Post Views | Collab | Publish | Team Strength |
|---|---|---:|---:|---:|---:|---:|
| **Andrew White (`@andrewwhite01`)** | FutureHouse co-founder; audited `c/291` prior art | 35.3K | 16.6K | 5/10 | 10/10 | 10/10 |
| **Jed L. Hubbs** | Primary-data audit of 46 Claude Conjectures ([Zenodo](https://doi.org/10.5281/zenodo.25456726)) | — | — | 8/10 | 9/10 | 9/10 |
| **Jeff Tang (`@jefftangx`)** | Built `openmgdb` (15B-protein MCP server) | 24.2K | 4.9K | 7/10 | 7/10 | 8/10 |
| **Kamen Petrov Levi** | 5+ Zenodo DOIs (`c/152`, `c/158`, `c/199`, `c/312`) | — | — | 8/10 | 9/10 | 8.5/10 |
| **Tom Biondi (`@tcb_dna`)** | Deep multi-omic `c/83` audit (59 BioProjects + PRIDE MS2) | 674 | 3.6K | 8/10 | 8/10 | 8/10 |
| **tuomo (`@7uomoki`)** | Lean 4 check of `c/01` | 4.3K | 183.6K | 6/10 | 7/10 | 7/10 |
| **Chen Zha (`@LinusZha`)** | AF3 + Kabsch RMSD (`c/317`, `c/163`) + Zenodo | 447 | 193.4K | 7/10 | 8/10 | 7.5/10 |
| **Cliff Jiang (`@CliffHJiang`)** | 12 raw-data controls (gnomAD + 970M reads) + Zenodo | 12 | 146 | 7/10 | 8/10 | 7.5/10 |
