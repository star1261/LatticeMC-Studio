"""Multi-architecture adapter for the staged support/portable.py builder."""
from __future__ import annotations

def build_libraries(args, support, arch, targets):
    import portable_base

    # Use only a new directory checked by release.py. No global install or
    # machine-specific location is required by the underlying compiler.
    with support.temporary_settings(base=(portable_base, dict(location=lambda: args.out))):
        builder = support.Install(args.celeritas, targets[-1], getattr(args, "jobs", 3))
    codes = portable_base.run_read(builder.nvcc, "--list-gpu-code").split()
    support.need(all("sm_" + t in codes for t in targets), "Incomplete compiler architecture support")
    if args.headers is not None:
        support.need(support.headers(args.headers) == support.tr.CT_HEADERS, "Unexpected CT-v2 headers")
    builder.preflight()
    builder.arch = arch
    builder.stamp["arch"] = arch
    if args.action == "preflight":
        print("Verified Celeritas inputs, compiler, CT headers and release targets", arch)
        return
    builder.start()
    builder.physical()
    builder.mapping()
    builder.navigation()
    builder.navigation(indexed=True)
    print("Validated release libraries", builder.out)
