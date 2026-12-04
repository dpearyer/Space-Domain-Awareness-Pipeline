# sda-pipeline

Space domain awareness pipeline.

## Layout

- `src/sda/data.py` — Step 1: data acquisition
- `src/sda/propagate.py` — Step 2: orbit propagation
- `src/sda/dynamics.py` — Step 3: dynamics
- `src/sda/conjunction.py` — Step 4: conjunction screening
- `scripts/run_pipeline.py` — end-to-end runner
- `tests/` — Step 5: tests
- `data/` — downloaded data (git-ignored)
- `plots/` — figures used in this README

## Setup

```bash
pip install -e ".[dev]"
```
