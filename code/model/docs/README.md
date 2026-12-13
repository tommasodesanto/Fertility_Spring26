# `code/model/docs/`

## Start with the stationary price equation

Open [Solving the housing and fertility model](READ_THE_MODEL.html) in a browser.
The guide starts with the equilibrium condition, then follows one household
through the decisions and population calculations needed to evaluate it.
Each chapter pairs economic questions and equations with numbered excerpts
from the Python files. Select a filename above an excerpt to see the full
function alongside the explanation. The single HTML file works offline.

The optional [state reader](../tools/read_household.py) and
[Bellman exercise](../tools/rebuild_household.py) use the October 5 Estate A
archive on Tommaso's Mac. The December transition has a separate source trail
in section 7. Section 8 includes the exercises and source notes. Read that
section before transferring an equation or result to a different run.

### Rebuilding the HTML

Edit [the Markdown source](READ_THE_MODEL.md). To quote Python directly from
the linked file, use a standalone paragraph such as
`[Python: function_name](path/to/file.py#L10-L16)`. Check the named function,
the lines and the surrounding economics after any change to the linked code.
The [builder](../tools/build_reading_guide.py)
combines it with the [template](../tools/reading_guide.html), [reader controls](../tools/reading_guide.js)
and the linked files as they exist at build time. A rebuild requires Pandoc,
Python and the local model and run files, including the December files outside
this checkout. Check those sources for changes before updating the embedded copy.
From the repository root run

```sh
python3 code/model/tools/build_reading_guide.py
```

## Earlier two-location model

Two HTML guides to the Python model code:

- **[`architecture.html`](architecture.html)** — dry reference doc. Top-to-bottom file-by-file
  walkthrough of `dt_cp_model/`. Use this when you need to navigate the code.

- **[`tour.html`](tour.html)** — Distill-style interactive tour. Math from the analytical
  notes, code excerpts from the model, and a full policy / GE-replay explorer
  driven by one inlined solver run. Use this when you want to *understand* the
  model, not just the directory layout.

## Rebuilding `tour.html`

```bash
cd code/model
make tour-rebuild         # re-runs the solver dump + reassembles the HTML
# or, finer-grained:
make tour-data            # only dump tour_data.json
make tour                 # only re-inline data + JS + code excerpts
```

The build steps:

1. `tools/dump_explorer_data.py` runs the Python solver at `setup.x0` (in `fast`
   mode) with `P.collect_ge_trace = True` and writes `tour_data.json`. This
   captures policy slices, GE iteration trace, moment targets/weights/model
   values, and a summary block. Takes ~20 s.
2. `tools/assemble_tour.py` reads `tools/tour_template.html`, extracts eight
   code excerpts from `kernels.py` and `solver.py` for the chapter-3 dual-view
   panels, inlines `tools/tour_widgets.js` and `tour_data.json`, and writes
   `tour.html`. Takes ~50 ms.

The resulting `tour.html` is self-contained (~4.3 MB, mostly the JSON) and opens
from `file://` — no server required. KaTeX, Prism, and Google Fonts come from
CDN, so an internet connection is needed for first render (after which the
browser cache covers offline opens).
