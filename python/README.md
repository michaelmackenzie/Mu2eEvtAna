# Python tools

| Path | What it is |
|---|---|
| `selection_config.py` | ROOT-free parser and validator of JSON selection sets (schema `mu2eevtana.selections/1`), the variable table, and the tree-branch alias table |
| `evtana_mcp/` | the stdio MCP server for the histogramming stage; see [../docs/mcp.md](../docs/mcp.md) |
| `tests/` | unit tests of both |

## selection_config.py

It reads the same files as the C++ loader (`src/SelectionConfig.cc`) and rejects the same malformed ones.

```bash
python3 python/selection_config.py config.json                  # validate, list the sets
python3 python/selection_config.py --variables [--markdown]     # the variable registry
python3 python/selection_config.py --aliases [--markdown]       # per-event tree branch -> variable
```

- `VARIABLES` lists the variables of the C++ registry (`src/SelectionVariables.cc`) in the same order. A test compares the
  two, so a variable is added to both.
- `TREE_ALIASES` maps each branch of the per-event trees (`Ana/Hist/trs_<id>/tree`) that holds the same quantity as a
  variable to that variable; `variable_for_branch`, `branch_for_variable` and `unmapped_branches` look it up. A test checks
  that every source is a tree branch (the list is compared with the branches booked in `src/Mu2eEvtAna.cc`) and every
  target is a registry variable.
- `load(path)` and `loads(text)` return a `SelectionConfig`; `Expr.evaluate(f)` evaluates a cut on values that `f(variable)`
  supplies.

See the "JSON selection sets" section of the main README for the file format.

## Tests

```bash
python3 -m unittest discover -s python/tests
```

They need no ROOT files and no muse environment. `tests/smoke_evtana_mcp.py` runs a real job by hand.
