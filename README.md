# UniForce: Newton Challenge 2026 submission

Can a device press on one point of the head using support only from nearby points on the same side, with no strap, glue or pin?

**Answer from this model:** not on a smooth, head-sized surface with short reach. It becomes possible where the surface curves tightly or has a small undercut, and an undercut copes far better with misplacement.

All evidence here is computational. Nothing has been tested on a head, a phantom or a physical device.

- [Findings](FINDINGS.md): results, method and limits
- [Challenge entry text](ENTRY.md), and [the entry with findings as a PDF](docs/UniForce_Newton_Challenge_Entry.pdf)
- [Original feature analysis](docs/UniForce_Feature_Analysis.pdf) and [V2 report](docs/UniForce_V2_Challenge_Report.pdf)

## Run it

```bash
pip install -r requirements.txt
python -m pytest            # seconds
python run_study.py         # about 10 minutes on 8 cores; rewrites results/
python make_figures.py      # rewrites figures/
```

The V2 program is kept in `v2/` with its own tests: `cd v2 && python -m unittest`.

## Layout

| Path | Contents |
|---|---|
| `uniforce/geometry.py` | Sphere grid, undercut, distance rules |
| `uniforce/contact.py` | Force balance with polygon friction bounds and exact circular cones |
| `uniforce/reserve.py` | Largest load held in every direction |
| `uniforce/passive.py` | Rigid frame on linear contact springs |
| `uniforce/meshfit.py` | Pad, frame clearance and insertion checks on a mesh |
| `uniforce/records.py` | Case records that can be saved and replayed |
| `run_study.py` | Every study in the findings |
| `results/` | CSV tables and `summary.json` |
| `v2/` | Original V2 solver, dashboard, calibration example and results |
