"""Resolve per-stain segmentation and object methods (--seg_method, --object_method).

Both options take a list of specs, each either ``STAIN=VALUE[,VALUE...]`` for one
stain or a bare ``VALUE[,VALUE...]`` for every stain not named. For each stain the
first value is its *primary* method; any others are comparisons.

Precedence, highest first: ``STAIN=`` on the command line, a bare value on the
command line, the built-in per-stain default, the built-in global default.

Imported by the Snakefile; kept free of Snakemake so it can be unit tested.
"""

import re
from dataclasses import dataclass, field

OBJECT_METHODS = ("watershed", "components", "daepeaks", "none")

# Object methods that only work on the output of particular mask methods:
# daepeaks reads the probability map that acenuc saves.
OBJECT_METHOD_SEG_METHODS = {"daepeaks": ("acenuc",)}

# The object method a mask method gets when --object_method does not name one
# for the stain: acenuc's nuclei are counted by daepeaks, not by connected
# components of its mask. Axons (trailmap) are not countable objects: field
# fraction is the readout.
SEG_METHOD_DEFAULT_OBJECT = {"acenuc": "daepeaks", "trailmap": "none"}


def object_applies(seg_method, object_method):
    """Whether ``object_method`` can run on ``seg_method``'s output."""
    needs = OBJECT_METHOD_SEG_METHODS.get(object_method)
    return needs is None or seg_method in needs


# Mask methods. ``p`` is the decimal separator, so names stay BIDS-safe.
_NUM = r"[0-9]+(?:p[0-9]+)?"
SEG_METHOD_PATTERNS = {
    "th": re.compile(r"^th[0-9]+$"),
    "otsu": re.compile(r"^otsu\+k[0-9]+i[0-9]+$"),
    "gmm": re.compile(rf"^gmm\+n[0-9]+k{_NUM}$"),
    "dog": re.compile(rf"^dog\+s{_NUM}r{_NUM}k{_NUM}$"),
    "lantern": re.compile(r"^lantern$"),
    "acenuc": re.compile(r"^acenuc$"),
    "delivr": re.compile(r"^delivr$"),
    "trailmap": re.compile(r"^trailmap$"),
    "cellseg3d": re.compile(r"^cellseg3d\+(?:segresnet|swinunetr|wnet3d)$"),
}


class SegPlanError(ValueError):
    """A --seg_method or --object_method spec that cannot be used."""


@dataclass
class StainPlan:
    """Methods for one stain; the first of each list is the primary."""

    stain: str
    seg_methods: list
    object_methods: list
    seg_source: str = "default"
    object_source: str = "default"

    @property
    def seg_method(self):
        return self.seg_methods[0]

    @property
    def object_method(self):
        return self.object_methods[0]

    @property
    def has_objects(self):
        return self.object_method != "none"

    @property
    def object_seg_method(self):
        """The seg method the primary objects come from: the primary seg method,
        or, for an object method tied to other mask methods (daepeaks), the
        first of this stain's seg methods it applies to."""
        for m in self.seg_methods:
            if object_applies(m, self.object_method):
                return m
        return self.seg_method

    def pairs(self, objects=True):
        """Every (seg_method, object_method) of this stain, primary first.

        With ``objects=False``, every seg method once (for mask-level outputs),
        paired with None.
        """
        if not objects:
            return [(m, None) for m in self.seg_methods]
        pairs = [
            (m, o)
            for m in self.seg_methods
            for o in self.object_methods
            if o != "none" and object_applies(m, o)
        ]
        # the primary pair first, also when the primary object method does not
        # apply to the primary seg method (daepeaks after acenuc, e.g.)
        primary = (self.object_seg_method, self.object_method)
        if primary in pairs:
            pairs.remove(primary)
            pairs.insert(0, primary)
        return pairs


@dataclass
class SegPlan:
    stains: dict = field(default_factory=dict)  # stain -> StainPlan

    def __iter__(self):
        return iter(self.stains.values())

    def __contains__(self, stain):
        return stain in self.stains

    def __getitem__(self, stain):
        return self.stains[stain]

    @property
    def stains_with_objects(self):
        return [s for s, p in self.stains.items() if p.has_objects]

    def stains_using(self, seg_method):
        """Stains that use ``seg_method`` (as primary or comparison)."""
        return [s for s, p in self.stains.items() if seg_method in p.seg_methods]

    def all_seg_methods(self):
        out = []
        for p in self:
            out += [m for m in p.seg_methods if m not in out]
        return out

    def describe(self):
        """One line per stain, for printing at start-up."""
        lines = []
        for p in self:
            seg = ",".join(p.seg_methods)
            obj = ",".join(p.object_methods)
            lines.append(
                f"  {p.stain}: seg_method {seg} ({p.seg_source}), "
                f"object_method {obj} ({p.object_source})"
            )
        return "\n".join(lines)

    def provenance(self):
        """List of dicts, one per (stain, seg method, object method)."""
        out = []
        for p in self:
            for m in p.seg_methods:
                for o in p.object_methods:
                    if not object_applies(m, o):
                        continue
                    out.append(
                        {
                            "Stain": p.stain,
                            "SegMethod": m,
                            "ObjectMethod": o,
                            "Primary": m == p.seg_method and o == p.object_method,
                            "SegSource": p.seg_source,
                            "ObjectSource": p.object_source,
                        }
                    )
        return out


def parse_specs(specs, option):
    """Split specs into (bare values or None, {stain: values}).

    Each value list keeps its order and drops repeats. A stain named twice, or
    two bare specs, is an error, so precedence is never ambiguous.
    """
    bare = None
    by_stain = {}
    for spec in specs or []:
        spec = str(spec).strip()
        if not spec:
            continue
        if "=" in spec:
            stain, _, values = spec.partition("=")
            stain = stain.strip()
            if not stain:
                raise SegPlanError(f"{option} {spec}: missing stain before '='")
            if stain in by_stain:
                raise SegPlanError(f"{option}: stain {stain} is given more than once")
            by_stain[stain] = _split_values(values, option, spec)
        else:
            if bare is not None:
                raise SegPlanError(
                    f"{option}: more than one spec without a stain ({spec}); give "
                    "several methods as one comma-separated list instead"
                )
            bare = _split_values(spec, option, spec)
    return bare, by_stain


def _split_values(values, option, spec):
    out = []
    for v in values.split(","):
        v = v.strip()
        if not v:
            raise SegPlanError(f"{option} {spec}: empty method")
        if v not in out:
            out.append(v)
    return out


def check_seg_method(method):
    if method.endswith("+inst"):
        raise SegPlanError(
            f"--seg_method {method}: the '+inst' suffix is no longer supported. "
            f"Use --seg_method {method[: -len('+inst')]} with --object_method "
            "watershed (or STAIN=watershed)."
        )
    if not is_seg_method(method):
        raise SegPlanError(
            f"--seg_method {method}: unknown method; expected one of th<value>, "
            "otsu+k<k>i<i>, gmm+n<n>k<k>, dog+s<s>r<r>k<k>, lantern, acenuc, delivr, "
            "trailmap or cellseg3d+<segresnet|swinunetr|wnet3d>"
        )


# The role of a deep-learning model (config ``models.<name>.role``): ``mask``
# models write a stain's probability / mask (mask methods, vessels); ``objects``
# models turn a mask method's output into instances or centres (object methods).
MODEL_ROLES = ("mask", "objects")


def is_seg_method(method):
    return any(p.match(method) for p in SEG_METHOD_PATTERNS.values())


def check_model_roles(models):
    """Check config ``models``: every entry has a valid ``role``, and a model
    named like a mask / object method has the role that method needs."""
    for name, entry in (models or {}).items():
        role = entry.get("role") if isinstance(entry, dict) else None
        if role not in MODEL_ROLES:
            raise SegPlanError(
                f"models.{name}: role {role!r}; expected one of {', '.join(MODEL_ROLES)}"
            )
        if name in OBJECT_METHODS and role != "objects":
            raise SegPlanError(
                f"models.{name}: an object method (--object_method {name}) needs "
                f"role 'objects', not {role!r}"
            )
        if is_seg_method(name) and role != "mask":
            raise SegPlanError(
                f"models.{name}: a mask method (--seg_method {name}) needs role "
                f"'mask', not {role!r}"
            )


def resolve_stain_models(name, entry, stains, spec):
    """({stain: key under models.<name>.stains it uses}, notes).

    A stain uses its own entry, else ``default`` (None / null / "none": an error
    for a stain without its own). `spec` formats the option for messages, e.g.
    ``"--seg_method {stain}=acenuc"``.
    """
    entry = entry or {}
    weights = entry.get("stains") or {}
    default = entry.get("default")
    if str(default).lower() in ("none", "null", ""):  # also from --config ...=null
        default = None
    if default is not None and default not in weights:
        raise SegPlanError(
            f"models.{name}.default: {default!r} is not in models.{name}.stains "
            f"({sorted(weights)})"
        )
    chosen, notes = {}, []
    for stain in stains:
        if stain in weights:
            chosen[stain] = stain
        elif default is not None:
            chosen[stain] = default
            notes.append(
                f"{spec.format(stain=stain)}: no models.{name}.stains entry for "
                f"{stain}, using the {default} model (models.{name}.default)"
            )
        else:
            raise SegPlanError(
                f"{spec.format(stain=stain)}: no models.{name}.stains entry for "
                f"{stain} (has {sorted(weights)}; models.{name}.default is null)"
            )
    return chosen, notes


def check_object_method(method):
    if method not in OBJECT_METHODS:
        hint = " (connected components are now 'components')" if method == "cc" else ""
        hint = " (instances are now 'watershed')" if method == "inst" else hint
        raise SegPlanError(
            f"--object_method {method}: expected one of {', '.join(OBJECT_METHODS)}"
            f"{hint}"
        )


def _resolve_one(stain, cli_bare, cli_by_stain, default_by_stain, default):
    if stain in cli_by_stain:
        return list(cli_by_stain[stain]), "cli"
    if cli_bare is not None:
        return list(cli_bare), "cli"
    if stain in default_by_stain:
        value = default_by_stain[stain]
        return (list(value) if isinstance(value, list) else [value]), "default"
    return (list(default) if isinstance(default, list) else [default]), "default"


def torch_has_cuda():
    """Whether the installed torch is built with CUDA (the gpu pixi env).

    Reads torch/version.py rather than importing torch, which takes over a
    second and would slow every parse of the Snakefile. This reflects the
    environment, not the machine, so it is the same on a GPU-less submit node
    as on the GPU nodes its jobs run on.
    """
    import importlib.util
    from pathlib import Path

    spec = importlib.util.find_spec("torch")
    if spec is None or not spec.origin:
        return False
    try:
        text = Path(spec.origin).with_name("version.py").read_text()
    except OSError:
        return False
    return version_py_has_cuda(text)


def version_py_has_cuda(text):
    """Whether torch's version.py text names a CUDA version (``cuda = '12.6'``)."""
    pattern = r"^cuda\s*(?::[^=]*)?=\s*['\"][^'\"]+['\"]"
    return re.search(pattern, text, re.M) is not None


def apply_gpu_fallback(plan, gpu_available, gpu_fallbacks, object_fallbacks=None):
    """Replace GPU methods by their CPU fallbacks when there is no GPU.

    ``gpu_fallbacks`` maps each GPU seg method to its fallback, and
    ``object_fallbacks`` each GPU object method (daepeaks) to its fallback.
    Methods that came from the built-in defaults are replaced (and reported);
    a GPU method asked for on the command line is an error, rather than a
    silent switch to another method or hours of CPU inference.

    Returns a list of notes describing the replacements.
    """
    notes = []
    if gpu_available:
        return notes
    object_fallbacks = object_fallbacks or {}
    for p in plan:
        gpu_obj = [o for o in p.object_methods if o in object_fallbacks]
        if not gpu_obj:
            continue
        if p.object_source == "cli":
            raise SegPlanError(
                f"--object_method {p.stain}={','.join(p.object_methods)}: "
                f"{', '.join(gpu_obj)} needs a GPU, and this environment has no "
                "CUDA-enabled torch. Run in the gpu pixi environment, pass --gpu yes "
                "if the jobs run where a GPU is available, or choose another object "
                f"method (e.g. {object_fallbacks[gpu_obj[0]]})."
            )
        new = []
        for o in p.object_methods:
            o = object_fallbacks.get(o, o)
            if o not in new:
                new.append(o)
        notes.append(
            f"{p.stain}: no GPU, so using object method {','.join(new)} instead of "
            f"the default {','.join(p.object_methods)} (--gpu, "
            "gpu_object_method_fallbacks)"
        )
        p.object_methods = new
        p.object_source = "default, no-GPU fallback"
    for p in plan:
        gpu_here = [m for m in p.seg_methods if m in gpu_fallbacks]
        if not gpu_here:
            continue
        if p.seg_source == "cli":
            raise SegPlanError(
                f"--seg_method {p.stain}={','.join(p.seg_methods)}: "
                f"{', '.join(gpu_here)} needs a GPU, and this environment has no "
                "CUDA-enabled torch. Run in the gpu pixi environment (pixi run -e "
                "gpu ...), pass --gpu yes if the jobs run where a GPU is available, "
                f"or choose another method (e.g. {gpu_fallbacks[gpu_here[0]]})."
            )
        new = []
        for m in p.seg_methods:
            m = gpu_fallbacks.get(m, m)
            if m not in new:
                new.append(m)
        notes.append(
            f"{p.stain}: no GPU, so using {','.join(new)} instead of the default "
            f"{','.join(p.seg_methods)} (--gpu, gpu_seg_method_fallbacks)"
        )
        p.seg_methods = new
        p.seg_source = "default, no-GPU fallback"
    return notes


def resolve_seg_plan(
    stains,
    stains_for_seg,
    seg_specs,
    object_specs,
    seg_defaults,
    object_defaults,
):
    """Build the SegPlan for the stains of a dataset.

    Parameters
    ----------
    stains : list of str
        Stains in the data.
    stains_for_seg : list of str
        Stains to segment if present (--stains_for_seg). Stains named with
        ``STAIN=`` in either option are segmented too.
    seg_specs, object_specs : list of str or None
        --seg_method and --object_method as given (None if not given).
    seg_defaults, object_defaults : dict
        ``{"default": value, "stains": {stain: value}}`` built-in defaults.

    Returns
    -------
    (SegPlan, list of str)
        The plan, and notes worth printing (e.g. stains named but not in the data).
    """
    seg_bare, seg_by_stain = parse_specs(seg_specs, "--seg_method")
    obj_bare, obj_by_stain = parse_specs(object_specs, "--object_method")

    for m in (seg_bare or []) + [m for v in seg_by_stain.values() for m in v]:
        check_seg_method(m)
    for m in (obj_bare or []) + [m for v in obj_by_stain.values() for m in v]:
        check_object_method(m)

    notes = []
    named = list(dict.fromkeys(list(seg_by_stain) + list(obj_by_stain)))
    for s in named:
        if s not in stains:
            notes.append(
                f"stain {s} given in --seg_method/--object_method is not in the data {stains}"
            )

    to_segment = [s for s in stains if s in stains_for_seg or s in named]

    plan = SegPlan()
    for stain in to_segment:
        seg_methods, seg_source = _resolve_one(
            stain,
            seg_bare,
            seg_by_stain,
            seg_defaults.get("stains") or {},
            seg_defaults["default"],
        )
        obj_methods, obj_source = _resolve_one(
            stain,
            obj_bare,
            obj_by_stain,
            object_defaults.get("stains") or {},
            object_defaults["default"],
        )
        for m in seg_methods:
            check_seg_method(m)
        for m in obj_methods:
            check_object_method(m)
        if "none" in obj_methods and len(obj_methods) > 1:
            raise SegPlanError(
                f"--object_method for {stain}: 'none' cannot be combined with other "
                "object methods"
            )
        if obj_source == "default" and seg_methods[0] in SEG_METHOD_DEFAULT_OBJECT:
            obj_methods = [SEG_METHOD_DEFAULT_OBJECT[seg_methods[0]]]
            obj_source = f"default for {seg_methods[0]}"
        if not object_applies(seg_methods[0], obj_methods[0]):
            needs = OBJECT_METHOD_SEG_METHODS[obj_methods[0]]
            raise SegPlanError(
                f"{stain}: the primary --object_method {obj_methods[0]} needs the "
                f"primary --seg_method to be one of {', '.join(needs)} (it reads "
                f"its probability map), not {seg_methods[0]}"
            )
        for o in obj_methods:
            needs = OBJECT_METHOD_SEG_METHODS.get(o)
            if needs and not any(m in needs for m in seg_methods):
                raise SegPlanError(
                    f"--object_method {stain}={o}: {o} needs one of the seg methods "
                    f"{', '.join(needs)} for {stain} (it reads its probability map); "
                    f"{stain} has --seg_method {','.join(seg_methods)}"
                )
        plan.stains[stain] = StainPlan(
            stain, seg_methods, obj_methods, seg_source, obj_source
        )
    return plan, notes
