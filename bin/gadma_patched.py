#!/usr/bin/env python3
"""gadma_patched.py — run GADMA 2.0.x with the ancestral-misidentification parameter working for structure models.

In GADMA 2.0.3, `Ancestral state misid error: True` never reaches StructureDemographicModel: the model creates its
p_misid variable only `if self.has_p_misid`, but has_p_misid is a property that is true only once p_misid exists,
and the line that would store the request (`# self.has_p_misid = has_p_misid`) is commented out. Every structure
model was therefore fitted without the parameter, whatever the setting said.

This launcher keeps the request on the model and makes has_p_misid report it, then hands over to GADMA's own
command line (`gadma.core.main`) with the same arguments. Nothing else in GADMA changes: the engines already apply
p_misid to the simulated spectrum, the code generators already write it into the model code, and structure changes
already carry its value over. Worker processes are forked, so they inherit the patch.

Three more patches change what GADMA stores and prints, never what it fits, so they are not part of PATCH_ID (which
is in each fit's checkpoint fingerprint: changing it would discard running fits):

- Memory. Every likelihood evaluation adds an entry to engine.saved_add_info, and the whole engine is sent to the
  shared results table each time a repeat improves. To update its own row a repeat also fetched every other
  repeat's engines. With 24 repeats of 20,000-40,000 evaluations this took gigabytes and killed fits after 1.5
  days. The table now gets the engine with the entries of the stored model only, and a repeat reads only its row.
- Resume. A repeat resumed after a finished structure stage did not put that stage's result back in the table, so a
  best value reached before the final stage was lost. It is now registered when the stage is restored.
- No CLAIC. With linked SNPs and bootstraps GADMA scores each repeat by CLAIC at the end of every structure stage,
  once more at the end, and again for every finished stage after a resume. Each time costs 500-1,000 simulations of a
  3-population model per step size, up to four step sizes ("Singular matrix"), hours in a large fit. The score is
  not usable: 2.0.3 takes the gradient on the data instead of on each bootstrap. The pipeline computes its own CLAIC
  (GADMA_CI) and reports the best log-likelihood. GADMA's AIC (unlinked SNPs) costs nothing and stays.

  gadma_patched.py -p params_file [--resume dir]     (exactly as `gadma`)
  gadma_patched.py --check                           (prints whether the patch is needed and works)
  gadma_patched.py --patch-id | --version
"""
import copy
import sys

PATCH_ID = "demorigin-misid-1"


def apply():
    """Patch StructureDemographicModel; returns True if the patch was needed (GADMA still has the bug)."""
    from gadma.models import structure_demographic_model as sdm
    cls = sdm.StructureDemographicModel
    if getattr(cls, "_demorigin_patch", None) == PATCH_ID:
        return True
    orig_init = cls.__init__

    def __init__(self, *args, **kwargs):
        # has_p_misid is the 9th positional argument (after initial/final structure and 6 flags)
        want = kwargs.get("has_p_misid", args[8] if len(args) > 8 else False)
        self._demorigin_want_p_misid = bool(want)
        orig_init(self, *args, **kwargs)

    def has_p_misid(self):
        return self.p_misid is not None or bool(getattr(self, "_demorigin_want_p_misid", False))

    cls.__init__ = __init__
    cls.has_p_misid = property(has_p_misid)
    cls._demorigin_patch = PATCH_ID
    patch_shared_table()
    patch_resume()
    return True


def slim_engine(engine, x):
    """A shallow copy of engine whose saved_add_info holds only the entries of x (the engine itself if it has none)."""
    info = getattr(engine, "saved_add_info", None)
    if not info or getattr(engine, "model", None) is None:
        return engine
    try:
        var2value = engine.model.var2value(x)
        key = tuple(var2value[v] for v in engine.model.variables)
        keep = {k: v for k, v in info.items() if k[0] == key}
    except Exception:       # another engine's key format: store it as GADMA does
        return engine
    out = copy.copy(engine)
    out.__dict__["saved_add_info"] = keep
    return out


def patch_shared_table():
    from gadma.core import shared_dict as sd
    core, base = sd.SharedDictForCoreRun, sd.SharedDict
    construct = core.construct_model

    def construct_model(self, group, engine, x, y):
        return construct(self, group, slim_engine(engine, x), x, y)

    class OwnRow:
        """Stands in for the shared dict inside one update: copies hold one repeat's row, writes go through."""
        def __init__(self, shared, process):
            self.shared, self.process = shared, process

        def keys(self):
            return [self.process] if self.process in self.shared else []

        def __getitem__(self, k):
            return self.shared[k]

        def __setitem__(self, k, v):
            self.shared[k] = v

    def one_row(name):
        method = getattr(base, name)

        def wrapper(self, process, *args, **kwargs):
            shared = self.dict
            if isinstance(shared, OwnRow):          # called from another wrapped update
                return method(self, process, *args, **kwargs)
            self.dict = OwnRow(shared, process)
            try:
                return method(self, process, *args, **kwargs)
            finally:
                self.dict = shared
        return wrapper

    core.construct_model = construct_model
    for name in ("_put_new_model_for_process", "update_best_model_for_process", "add_model_for_process"):
        setattr(base, name, one_row(name))


def patch_resume():
    from gadma.core.core_run import CoreRun
    end_of_stage = CoreRun.intermediate_callback

    def intermediate_callback(self, x, y):
        # a stage fitted in this process has registered its result already, through the optimisers' callbacks; one
        # restored from a checkpoint has not
        if self.x_best is None or y > self.y_best:
            self.base_callback(x, y)
        if self.claic_score:
            return None
        return end_of_stage(self, x, y)

    CoreRun.intermediate_callback = intermediate_callback


def check():
    """Build a 2-population structure model with the request on and report whether p_misid is a parameter."""
    from gadma.models import StructureDemographicModel as M
    kw = dict(has_migs=True, has_sels=False, has_dom=False, has_dyns=True, sym_migs=False, frac_split=True)
    before = any(v.name == "p_misid" for v in M([1, 1], [1, 1], has_p_misid=True, **kw).variables)
    apply()
    after = any(v.name == "p_misid" for v in M([1, 1], [2, 1], has_p_misid=True, **kw).variables)
    m = M([1, 1], [2, 1], has_p_misid=True, **kw)
    m.increase_structure()
    grown = any(v.name == "p_misid" for v in m.variables)
    off = any(v.name == "p_misid" for v in M([1, 1], [1, 1], has_p_misid=False, **kw).variables)
    print(f"{PATCH_ID}: p_misid without patch={before}, with patch={after}, after structure increase={grown}, "
          f"when not requested={off}")
    return after and grown and not off


if __name__ == "__main__":
    if sys.argv[1:] == ["--version"]:        # this launcher's version (GADMA's own: `gadma --version`)
        import os
        sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
        from demorigin_version import VERSION
        print(VERSION)
        sys.exit(0)
    if sys.argv[1:] == ["--check"]:
        sys.exit(0 if check() else 1)
    if sys.argv[1:] == ["--patch-id"]:
        print(PATCH_ID)
        sys.exit(0)
    apply()
    from gadma.core import main
    sys.argv[0] = "gadma"
    sys.exit(main())
