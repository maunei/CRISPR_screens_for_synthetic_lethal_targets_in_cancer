"""Path resolution for every step. Values come from settings.sh via the environment;
the fallbacks let a step run standalone from inside the workflow folder."""
import os

_here = os.path.dirname(os.path.abspath(__file__))
WORKFLOW = os.environ.get("WORKFLOW") or os.path.dirname(_here)
DATA     = os.environ.get("DATA")     or os.path.join(WORKFLOW, "input")
RESULTS  = os.environ.get("RESULTS")  or os.path.join(WORKFLOW, "results")
TOOLS    = os.environ.get("TOOLS")    or ""

# the authors' published outputs, used only for comparison, never as an input
AUTHORS = os.path.join(DATA, "supplements")
COUNTS  = os.path.join(DATA, "authors_sgrna_counts")
DEPMAP  = os.path.join(DATA, "depmap_24Q2")

def out(*parts):
    """A path under results/, creating its directory."""
    p = os.path.join(RESULTS, *parts)
    os.makedirs(os.path.dirname(p) if os.path.splitext(p)[1] else p, exist_ok=True)
    return p

def need(path, what):
    if not os.path.exists(path):
        raise SystemExit("missing %s: %s\n  run input/fetch_data.sh first" % (what, path))
    return path

def _yaml(key, default=None):
    """Read one flat 'key: value' pair: settings.local.yaml first, then settings.yaml."""
    for name in ("settings.local.yaml", "settings.yaml"):
        f = os.path.join(WORKFLOW, name)
        if not os.path.exists(f):
            continue
        for line in open(f):
            line = line.split("#", 1)[0]
            if ":" in line:
                k, _, v = line.partition(":")
                if k.strip() == key:
                    return os.path.expandvars(v.strip())
    if default is None:
        raise SystemExit("FATAL: '%s' missing from settings.yaml" % key)
    return default

# settings.yaml is the single source of truth; the environment (set by settings.sh)
# wins when present, so a step run under the shell pipeline and a step run on its
# own see the same values.
BAGEL_SEED = int(os.environ.get("BAGEL_SEED") or _yaml("bagel_seed", "42"))
TOP_N      = int(os.environ.get("TOP_N") or _yaml("top_n", "50"))
CONTROLS   = set(filter(None, (os.environ.get("CONTROL_LABELS")
                               or _yaml("control_labels", "LacZ,EGFP,luciferase")).split(",")))

# Writing a .csv.gz: pass compression={"method": "gzip", "mtime": 0}. gzip stores the
# compression time in its header, so without this the compressed bytes differ between
# runs even when the data is identical - which is exactly what the 14 Dec 2026
# replicate found on five files.
GZIP = {"method": "gzip", "mtime": 0}
