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

  gadma_patched.py -p params_file [--resume dir]     (exactly as `gadma`)
  gadma_patched.py --check                           (prints whether the patch is needed and works)
  gadma_patched.py --patch-id | --version
"""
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
    return True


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
