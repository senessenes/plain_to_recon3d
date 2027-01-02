# Plain-to-Recon

Plain-to-Recon finds the **Recon3D** metabolite that belongs to a compound name. It needs only the name: no formula, mass or database number.

| You write | You get |
|---|---|
| `Grape sugar` | `glc__D` (D-Glucose) |
| `2,5-Diaminovaleric acid` | `orn` (Ornithine) |
| `TMAO` | `M03054` (Trimethylamine N-Oxide) |
| `PC(16:0/18:1)` | `pchol_hs` (Phosphatidylcholine), labelled as class only |
| `Caffeine` | no match, because it is not in Recon3D |

It runs on your own computer. Your names are not sent anywhere.

1. [How to use it](#1-how-to-use-it)
2. [Architecture](#2-architecture)
3. [Extra correction rules](#3-extra-correction-rules)

---

## 1. How to use it

### Install

Tested with Python 3.14 on Linux. A GPU is faster but not required.

```bash
git clone https://github.com/senessenes/plain_to_recon3d.git
cd plain_to_recon3d
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

### Get access to the trained model

The trained model is free, but you need to ask for access once:

1. Log in to [Hugging Face](https://huggingface.co) (an account is free), open the [model page](https://huggingface.co/lalettayin48/plain-to-recon-ce) and ask for access. I see your username and email address, and approve requests by hand.
2. Create a token of the type "Read" in your [Hugging Face settings](https://huggingface.co/settings/tokens).
3. Log in on your computer with this token:

```bash
.venv/bin/hf auth login
```

The first run then downloads two models (about 420 MB each): the trained model and SapBERT, which is public. After that, no internet connection is needed.

### Run

```bash
# A few names
.venv/bin/python reconcile.py --names "Grape sugar" "Palmitoyl-CoA" "Caffeine"

# A table (.csv or .tsv). Without --column, the first column is used
.venv/bin/python reconcile.py metabolites.csv --column name -o matches.csv

# A text file with one name per line
.venv/bin/python reconcile.py names.txt -o matches.csv
```

To try it with a small table, use `examples/ornek_metabolitler.csv`.

### Read the result

Every name gets one of four labels:

- `MATCHED`: the compound is in Recon3D.
- `ONE_OF_SEVERAL`: the name lists several lipids that were measured as one signal. The entry is right for only one of them.
- `CLASS_ONLY`: the name is a lipid, and Recon3D has only the entry of its whole class.
- `UNMATCHED`: no match.

**Only `MATCHED` is an exact match.** Do not count `ONE_OF_SEVERAL` and `CLASS_ONLY` as one.

The most important columns are:

| Column | Meaning |
|---|---|
| `query` | The name as you wrote it |
| `status` | `MATCHED`, `ONE_OF_SEVERAL`, `CLASS_ONLY` or `UNMATCHED` |
| `base_id`, `recon_name` | The Recon3D metabolite, without compartment. For `ONE_OF_SEVERAL`: the entry of one of the lipids. For `CLASS_ONLY`: the entry of the lipid class |
| `probability` | How sure the model is (0 to 1). Empty if the lipid rules decided |
| `review_reasons` | **Empty: the name itself confirms the match.** Filled: check this match, the text says why |
| `source` | Who decided: `model`, `dictionary` (the exact name or code is known), `lipid_rule` or `curated` (your own decision) |
| `recon3d_version` | `3.01 only`: this compound is not in the BiGG version of Recon3D |
| `alt1_…`, `alt2_…`, `alt3_…` | The best candidates |

### Useful options

| Option | What it does |
|---|---|
| `--review` | Marks uncertain matches as `REVIEW` and confirmed ones as `AUTO`. Use it when a wrong match is costly |
| `--recon bigg` | Uses only the 2,797 compounds of the BiGG version. Use it if you work with the BiGG model |
| `--no-lipid-rules` | Turns the lipid step off (it is on by default): no `ONE_OF_SEVERAL` and no `CLASS_ONLY` |
| `--no-formula-check` | Turns the formula check off (it is on by default) |
| `--device cpu` | Runs without a GPU |
| `--help` | Shows all options |

### Correct a result yourself

1. Write the right Recon3D id in the `decision` column of the output file, or `NONE` if the compound is not in Recon3D.
2. Save your decisions:
   ```bash
   .venv/bin/python reconcile.py --import-decisions matches.csv
   ```
3. From now on, these names always get your answer.

### Use it in Python

```python
from reconcile import Reconciler

rec = Reconciler()
for r in rec.match(["NADH", "Grape sugar", "Caffeine"]):
    print(r.query, r.status, r.base_id, r.probability, r.review_reasons)
```

---

## 2. Architecture

```mermaid
flowchart TD
    A["Compound name"] --> B["Clean the name"]
    B --> L{"A lipid with<br/>fatty acids?"}
    L -->|yes| R["Lipid rules"]
    R --> G["MATCHED, ONE_OF_SEVERAL,<br/>CLASS_ONLY or UNMATCHED"]
    L -->|no| C["Step 1: find 20 candidates<br/>spelling + synonyms + SapBERT"]
    C --> D["Step 2: score the candidates<br/>cross-encoder + calibrator"]
    D --> E["Step 3: check the name and decide<br/>dictionaries + rules"]
    E --> F["MATCHED or UNMATCHED"]
```

### Before the model: lipid rules

Names such as `PC(16:0/18:1)` or `1-palmitoyl-2-oleoyl-GPC` say which class the lipid has and which fatty acids. Rules read both, so the model is not needed:

| Recon3D has | Answer | Example |
|---|---|---|
| this exact lipid | `MATCHED` | `PC(16:0/0:0)` → `pcholpalm_hs` |
| one of several lipids in the name | `ONE_OF_SEVERAL` | `sphingomyelin (d18:1/14:0, d16:1/16:0)` → `sphmyln18114_hs`, the entry of d18:1/14:0 |
| only the class | `CLASS_ONLY` | `PC(16:0/18:1)` → `pchol_hs` |
| neither | `UNMATCHED` | `PC(P-16:0/18:1)` |

If a name does not say where the double bonds are, the usual fatty acid is meant: `18:1` is oleic acid. A name that the rules cannot read completely goes to the model, like all other names.

Acylcarnitines and fatty acids are read in the same way: `carnitine(16:0)` → `pmtcrn`, `mead acid (20:3n9)` → `M02457`. Recon3D has no class entry for them, so they never get `CLASS_ONLY`. If a name gives only the total chain length, like `SM(d42:0)`, the answer is the class.

This step is on by default. In comparisons with other methods, the tool with this step is called **Plain-to-Recon + lipid rules**. The earlier version, without this step and without the formula check (`--no-lipid-rules --no-formula-check`), is called **Plain-to-Recon**.

### Step 1: Find candidates

Two searches look for similar names among the 4,070 compounds:

- **Spelling search:** compares short pieces of the names (2 to 4 letters). It also knows the synonyms in our dictionary and common spelling variants.
- **Meaning search:** [SapBERT](https://huggingface.co/cambridgeltl/SapBERT-from-PubMedBERT-fulltext), a language model for biomedical names, finds names with a similar meaning even if they are spelled differently.

Exact name matches come first. The rest of the 20 places is filled from both searches.

### Step 2: Score the candidates

- **Cross-encoder:** a model that reads the written name and one candidate together and scores how well they fit. We trained it for this task, starting from SapBERT. The weights are [on Hugging Face](https://huggingface.co/lalettayin48/plain-to-recon-ce); you need to [ask for access](#get-access-to-the-trained-model).
- **Calibrator:** turns the scores into probabilities. It also gives a probability for "none of these", so the tool can leave a name unmatched.

### Step 3: Check and decide

A model can be very sure about a compound that is only *similar*. So the name is also looked up in two dictionaries:

- **Recon3D names and synonyms**, from ChEBI, VMH, HMDB, LIPID MAPS, SwissLipids and RefMet.
- **All English names in ChEBI**, including compounds that are not in Recon3D. This shows when a name belongs to another compound.

The first line that fits decides:

1. You made a decision for this name: use it.
2. The name is exactly a Recon3D code or name: use that metabolite.
3. The name is a known name of exactly one metabolite: use that metabolite.
4. The name is a lipid that the lipid rules can read: use their answer.
5. Otherwise: take the best candidate of the model and apply the rules below.

If a dictionary links a single lipid to the entry of a whole class, line 3 does not count, and the answer is `CLASS_ONLY`.

### The compound list

The list has the 2,797 compounds of Recon3D in BiGG and 1,273 more that only Recon3D 3.01 has. Each name is first decided with the BiGG compounds. A compound from 3.01 is used only if the name confirms it or the BiGG list has no answer.

### Where to find it in the code

| File | Content |
|---|---|
| `reconcile.py` | Command line, Python class and the order of the decisions |
| `plain_to_recon/lipid_rules.py` | Lipid rules, with the table of the class entries |
| `plain_to_recon/name_formula.py` | Formula check |
| `plain_to_recon/stage1_hybrid.py` | Step 1 |
| `plain_to_recon/stage2.py`, `stage3_assigner.py` | Step 2: cross-encoder and calibrator |
| `plain_to_recon/name_evidence.py`, `review_policy.py` | Step 3: name check and decision |
| `plain_to_recon/input_filter.py`, `query_rules.py` | Cleaning rules |

---

## 3. Extra correction rules

We added these rules after we had looked at typical mistakes. All of them are on by default.

### Before the search: clean the name

| Problem | Rule | Example |
|---|---|---|
| `_` and `^` in place of `,` and `'` | Put the right character back | `2_3-Bisphosphoglyceric acid` → `2,3-…` |
| Labels from GC-MS | Remove the label | `Glycine, 3TMS` → `Glycine` |
| Mass and time from the instrument | Remove them | `L-Glutamine _mz147.07608@RT1.688min` → `L-Glutamine` |
| Short peptide names | Write them out | `Leu-Leu` → `Leucylleucine` |
| Recon3D has only an abbreviation | Add the full names | `Deoxyguanosine diphosphate` → `dgdp` |

The output always keeps the name as you wrote it.

### Choose the right form

| Problem | Rule | Example |
|---|---|---|
| D or L is not given | Take the usual form: D for sugars, L for the rest | `Glucose` → D-Glucose, `Alanine` → L-Alanine |
| The input is a Recon3D code | Read it exactly, with upper and lower case | `nac` → Nicotinate, `NAC` → N-acetyl-L-cysteine |
| Several names in one cell (`A;B;C`) | Match each name alone, then take the best one | `Thalidomide;Thymidine;Telbivudine` → Thymidine |
| Several lipids in one name | Take the one that Recon3D has, with the label `ONE_OF_SEVERAL` | `sphingomyelin (d18:1/14:0, d16:1/16:0)` → the d18:1/14:0 entry |

### Prevent wrong matches

With these rules the answer is `UNMATCHED`, even if the model is sure.

| Problem | Rule | Example |
|---|---|---|
| The name belongs to another compound | No match | `Lys-Glu` is not Lys-Glu-Glu |
| The name implies another formula | No match | `leucylglutamine` is not leucyl-glycine |
| The name is another isomer (`allo-`, `2',3'-cyclic`) | No match | `allo-threonine` is not threonine |
| The name is the other mirror form | No match | `D-Lysine` is not L-Lysine |
| Recon3D links a compound to a wrong name | Ignore the links we found to be wrong | `chiro-inositol` is not myo-inositol |

The formula check works out the formula from the parts of the name (`leucyl` + `glutamine`). If it does not know a part, it does not check the name.

### When the name does not settle it

| Case | Rule |
|---|---|
| No dictionary knows the name | Match only if the probability is at least 0.50. For compounds that only 3.01 has: 0.90 |
| The name is one letter away from a known name | Same limit, and only if one metabolite fits. `Olic acid` could be oleic or folic acid, so it gets no match |
| A dictionary connects the name only loosely | Match only if the probability is at least 0.25 |
| The name fits several metabolites | Match the best one and name the others in `review_reasons`. Example: `Caproic acid` |

With `--review`, the uncertain cases in the last two tables are marked `REVIEW`, so you can decide.

To switch rules off for a test, use `--no-query-rules` (name cleaning and the D/L rule), `--no-name-check` (the name check), `--no-formula-check` (the formula check) or `--no-lipid-rules` (the lipid step).

---

## Good to know

- A compound that is not in Recon3D can still get a wrong match, most often if its name is in no dictionary. Use `--review` for important work.
- KEGG data is not in this repository because of its license. You need it only to train the model again: `scripts/data/fetch_kegg_compounds.py`.
- Test results and the history of the project are in separate files (in Turkish): [yenilikler.md](yenilikler.md), [results/son_test_sonuclari.md](results/son_test_sonuclari.md) and [results/deney_raporu.md](results/deney_raporu.md).

## License

The code is under the [MIT license](LICENSE). The data in `data/` comes from other projects and keeps their terms; some of them allow only non-commercial use. See [data/LICENSES.md](data/LICENSES.md).
