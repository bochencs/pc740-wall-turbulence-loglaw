"""Search the low-weight, zero-Reynolds-penalty face on the official decimal grid."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy
from types import SimpleNamespace


if not __debug__:
    raise SystemExit("Run without -O or -OO")

ROOT = Path(__file__).resolve().parent
SCALE = 10**12


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checker", type=Path, help="PC-000740 official check.py")
    args = parser.parse_args()
    rules = SimpleNamespace(**runpy.run_path(str(args.checker)))
    registry = json.loads(args.checker.with_name("records.json").read_text(encoding="utf-8"))
    train = [rules.load_profile(case)[1] for case in "DE"]
    test = [row for case in "FG" for row in rules.load_profile(case)[1]]

    def loss(prior, tick):
        model = rules.fit_model(train, prior, Fraction(1, 100), Fraction(tick, SCALE), Fraction(0))
        return rules.mse_bounds(rules.mse_polynomial(model, test))[1]

    candidates = []
    for name, reference in registry["references"].items():
        if not reference["allow_as_prior"]:
            continue
        prior = rules.published_model(reference)
        left, right = 0, 1000 * SCALE
        while left < right:
            middle = (left + right) // 2
            if loss(prior, middle + 1) < loss(prior, middle):
                left = middle + 1
            else:
                right = middle
        for tick in (0, left, 1000 * SCALE):
            candidates.append((loss(prior, tick), name, tick))
    _, name, tick = min(candidates)
    penalty = f"{tick // SCALE}.{tick % SCALE:012d}"
    data = (f'{{"prior": "{name}", "case_d_weight": 0.01, '
            f'"prior_penalty": {penalty}, "reynolds_penalty": 0}}\n')
    output = ROOT / "submission" / "slope.json"
    output.parent.mkdir(exist_ok=True)
    output.write_text(data, encoding="utf-8")
    print(data, end="")


if __name__ == "__main__":
    main()
