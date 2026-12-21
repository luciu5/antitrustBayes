"""Resolve the development or certification inputs for both QA jobs."""
import json
import os
import re
from pathlib import Path


def select_refs(env, manifest):
    packages = ("antitrust", "coordination", "trade")
    certified = env["RELEASE_CERTIFICATION"] == "true"
    pinned = env["RELEASE_BRANCH_BUILD"] == "true"
    if pinned and not certified:
        refs = json.loads(Path(manifest).read_text())
        if not isinstance(refs, dict) or set(refs) != set(packages):
            raise ValueError(f"{manifest} must pin exactly {packages}")
    else:
        suffix = "_RELEASE_SHA" if certified else "_REQUESTED_REF"
        refs = {name: env[name.upper() + suffix] for name in packages}

    for name, ref in refs.items():
        if certified or pinned:
            if not isinstance(ref, str) or not re.fullmatch(r"[a-fA-F0-9]{40}", ref):
                raise ValueError(f"{name} requires a full 40-character SHA")
            refs[name] = ref.lower()
        elif not re.fullmatch(r"[a-zA-Z0-9_./-]+", ref):
            raise ValueError(f"Invalid {name} development ref")
    return refs


if __name__ == "__main__":
    refs = select_refs(os.environ, "ci/release-dependencies.json")
    with open(os.environ["GITHUB_OUTPUT"], "a") as output:
        for name, ref in refs.items():
            print(f"{name}_ref={ref}", file=output)
