"""Where the files are. Every program takes the places of its files from here."""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # search/
REPO = os.path.dirname(ROOT)                                          # the repository

CPP_BUILD = os.path.join(ROOT, "cpp", "build")
LIBUFC = os.path.join(CPP_BUILD, "libufc.so")        # the evaluator, built by `make` in search/cpp/
LIBLR = os.path.join(CPP_BUILD, "liblr.so")          # the evaluator of the LR trees only (python/acute/lr_eval.py)
LIBUFC_LR = os.path.join(CPP_BUILD, "libufc_lr.so")  # the evaluator for up to 40 vertices and 72 faces (lr_eval.py uses it for the embedding test)

EXAMPLES = os.path.join(REPO, "polyhedra")           # the polyhedra with integer coordinates
RESULTS = os.path.join(ROOT, "records")              # the records of the search that found the polyhedra of the paper
GRAPHS = os.path.join(RESULTS, "graphs.json")        # the graphs and the sets N used by the search
DATA = os.path.join(ROOT, "data")                    # lists of graphs (not used by the search of the paper)
RUNS = os.path.join(ROOT, "runs")                    # the raw logs of new searches (not kept in the repository)


def runs(name):
    """The folder for the logs of a search (runs/<name>/), made if needed."""
    d = os.path.join(RUNS, name)
    os.makedirs(d, exist_ok=True)
    return d
