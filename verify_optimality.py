"""Independent integer Bernstein proof for PC-000740; no checker imports."""

import argparse
from bisect import bisect_left
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
import json
from math import comb, lcm, nextafter
from pathlib import Path


if not __debug__:
    raise SystemExit("Run without -O or -OO")

ROOT = Path(__file__).resolve().parent
FILES = {
    2000: "c001aacb9b92e0b76e6011988e35510d5de9f30b9195b3ff3b8d0c1094ab09c1",
    3000: "25c9971cdf7bdb00037ec451f62130297412abd88e8c50aab101ce10c6d7d320",
    6000: "4c5839cb5d8628be0494e1abd20c54b54aa9aeac43616093bc716ca626ee13d2",
    12000: "959fc0658232b929e3b0a08780cd8736e23d2380fbf38b0aca4f2c6369be44ef",
}
WINNER = "mn2023_superpipe"
PENALTY = Fraction("0.565193344532")
LOWER = Fraction("0.00315931872141222642855624211806822555")
UPPER = Fraction("0.00315931872141222642855624211821206993")
SPLIT = Fraction("0.565193344532119954162")
DEGREES = (8, 4, 4)
CONSTANT = (0, 0, 0, 0)
LOG = (0, 0, 0, 1)


def profile(directory, label):
    data = (directory / "data" / f"Pipe_profiles_Retau{label}.dat").read_bytes()
    assert sha256(data).hexdigest() == FILES[label]
    lines = data.decode("ascii").splitlines()
    reynolds, = [Fraction(line.split("=")[1].strip()) for line in lines
                 if "Friction Reynolds number" in line]
    rows = [line.split() for line in lines if line.strip() and not line.lstrip().startswith("%")]
    stations = [Fraction(row[0]) / reynolds for row in rows]
    velocities = [Fraction(row[1]) for row in rows]
    values = []
    for number in range(7):
        edge = Fraction(10, 9)**number / 10
        index = bisect_left(stations, edge)
        assert 0 < index < len(rows)
        slope = (velocities[index] - velocities[index - 1]) / (stations[index] - stations[index - 1])
        values.append(velocities[index] + slope * (edge - stations[index]))
    ratio = 3000 / reynolds
    widths = [Fraction(10, 9)**index for index in range(6)]
    return [(1, width, ratio, width * ratio, values[index + 1] - values[index])
            for index, width in enumerate(widths)]


def combine(terms):
    result = {}
    for factor, poly in terms:
        for key, value in poly.items():
            result[key] = result.get(key, 0) + factor * value
    return {key: value for key, value in result.items() if value}


def multiply(left, right):
    result = {}
    for first, one in left.items():
        for second, two in right.items():
            key = tuple(one_power + two_power for one_power, two_power in zip(first, second))
            result[key] = result.get(key, 0) + one * two
    return result


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return combine(((-1)**index, multiply(entry, determinant(
        [row[:index] + row[index + 1:] for row in matrix[1:]])))
        for index, entry in enumerate(matrix[0]) if entry)


def normal_rows(train):
    def entry(row, col):
        first, second = [sum(sample[row] * sample[col] for sample in group) for group in train]
        return {CONSTANT: Fraction(first + 100 * second, 606),
                (1, 0, 0, 0): Fraction(99 * (first - second), 606)}
    return [[entry(row, col) for col in range(5)] for row in range(4)]


def reference_vector(reference):
    return [{LOG: 1 / Fraction(reference["kappa"])},
            {CONSTANT: Fraction(reference["outer_slope"]) / 90}, {}, {}]


def cramer(normal, prior):
    matrix, target = [], []
    for index, row in enumerate(normal):
        penalty = {(0, 1, 0, 0) if index < 2 else (0, 0, 1, 0): 1}
        line = row[:4]
        line[index] = combine([(1, line[index]), (1, penalty)])
        matrix.append(line)
        target.append(combine([(1, row[4]), (1, multiply(penalty, prior[index]))]))
    numerators = [determinant([row[:col] + [value] + row[col + 1:]
                               for row, value in zip(matrix, target)]) for col in range(4)]
    return numerators + [determinant(matrix)]


def objective(model, test):
    common = lcm(*(value.denominator for poly in model for value in poly.values()))
    integers = [{key: int(common * value) for key, value in poly.items()} for poly in model]
    units = lcm(*(value.denominator for row in test for value in row))
    squares = []
    for row in test:
        features = (*row[:4], -row[4])
        residual = combine((int(units * factor), poly) for factor, poly in zip(features, integers))
        squares.append(multiply(residual, residual))
    denominator = multiply(integers[-1], {LOG: units})
    return combine((1, square) for square in squares), multiply(denominator, denominator)


def log_interval():
    ratio = Fraction(1, 19)
    lower = 2 * sum(ratio**power / power for power in range(1, 46, 2))
    upper = lower + 2 * ratio**47 / (47 * (1 - ratio**2))
    common = lcm(lower.denominator, upper.denominator)
    return int(lower * common), int(upper * common), common


def margin(objective_parts, bound, direction=1):
    squares, denominator = objective_parts
    poly = combine([(direction * bound.denominator, squares),
                    (-12 * direction * bound.numerator, denominator)])
    low, high, scale = log_interval()
    result = {}
    for powers, coefficient in poly.items():
        index, degree = powers[:3], powers[3]
        assert degree <= 2 and all(power <= limit for power, limit in zip(index, DEGREES))
        endpoint = low if coefficient > 0 else high
        result[index] = result.get(index, 0) + coefficient * endpoint**degree * scale**(2 - degree)
    return result


def transform(degree, left, right):
    scale = lcm(left.denominator, right.denominator)
    origin, width = int(scale * left), int(scale * (right - left))
    common = lcm(*(comb(degree, power) for power in range(degree + 1)))
    return [[scale**(degree - power) * sum(
        comb(power, order) * origin**(power - order) * width**order
        * comb(index, order) * (common // comb(degree, order))
        for order in range(min(index, power) + 1))
        for power in range(degree + 1)] for index in range(degree + 1)]


def along_axis(data, axis, matrix):
    result = {}
    for key, value in data.items():
        for index, row in enumerate(matrix):
            target = key[:axis] + (index,) + key[axis + 1:]
            result[target] = result.get(target, 0) + value * row[key[axis]]
    return result


def bernstein(poly, box):
    for axis, (degree, interval) in enumerate(zip(DEGREES, box)):
        poly = along_axis(poly, axis, transform(degree, *interval))
    return poly


def certify(poly, box, depth=0):
    assert depth <= 60 and all(0 <= left <= right for left, right in box)
    coefficients = bernstein(poly, box)
    assert len(coefficients) == 225
    worst = min(coefficients, key=coefficients.get)
    if coefficients[worst] > 0:
        return 1
    axes = [axis for axis in range(3) if 0 < worst[axis] < DEGREES[axis]]
    assert axes, f"Nonpositive corner at {box}"

    def neighbors(axis):
        return sum(coefficients[worst[:axis] + (worst[axis] + shift,) + worst[axis + 1:]]
                   for shift in (-1, 1))

    axis = max(axes, key=neighbors)
    start, stop = box[axis]
    middle = Fraction(start + stop, 2)
    return sum(certify(poly, box[:axis] + (interval,) + box[axis + 1:], depth + 1)
               for interval in ((start, middle), (middle, stop)))


def prove(poly, boxes):
    count = sum(certify(poly, box) for box in boxes)
    print(f"  {count} positive boxes, {225 * count} coefficients")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier", type=Path, help="directory containing records.json and data/")
    directory = parser.parse_args().verifier
    candidate = json.loads((ROOT / "submission" / "slope.json").read_text(encoding="utf-8"),
                           parse_float=Fraction)
    assert candidate == {"prior": WINNER, "case_d_weight": Fraction(1, 100),
                         "prior_penalty": PENALTY, "reynolds_penalty": 0}
    raw = (directory / "records.json").read_bytes()
    assert sha256(raw).hexdigest() == "01b5371c3c4fb067f3312b714a85c5b737f2a9eb3c7338cb837d34b2738df85b"
    registry = json.loads(raw, parse_float=Fraction)
    assert registry["calibration_limits"] == {"case_d_weight": [Fraction(1, 100), 100],
                                               "penalty": [0, 1000]}
    first, second, third, fourth = [profile(directory, label) for label in FILES]
    normal, test = normal_rows((first, second)), third + fourth
    weights, penalties = (0, 1), (0, 1000)
    tick = Fraction(1, 10**12)
    assert len(registry["references"]) == 8 and registry["references"][WINNER]["allow_as_prior"]
    for name, entry in registry["references"].items():
        prior = reference_vector(entry)
        direct = objective(prior + [{CONSTANT: 1}], test)
        assert margin(direct, UPPER)[0, 0, 0] > 0
        if not entry["allow_as_prior"]:
            continue
        print(name, flush=True)
        parts = objective(cramer(normal, prior), test)
        if name != WINNER:
            prove(margin(parts, UPPER), [(weights, penalties, penalties)])
            continue
        point = ((0, 0), (PENALTY, PENALTY), (0, 0))
        assert min(bernstein(margin(parts, UPPER, -1), point).values()) > 0
        small = Fraction(1, 50)
        radius = Fraction(1, 10**18)
        bands = [(0, Fraction(1, 10)), (Fraction(1, 10), 1000)]
        cuts = (0, small, SPLIT - radius, SPLIT + radius, 5, 1000)
        prove(margin(parts, LOWER), list(product([weights], pairwise(cuts), bands)))
        next_weight = Fraction(1, 100) + tick
        first_positive = (100 * next_weight - 1) / (99 * (1 + next_weight))
        outside = [(0, small), (small, PENALTY - tick), (PENALTY + tick, 5), (5, 1000)]
        boxes = list(product([weights], outside, bands))
        boxes.extend(((first_positive, 1), (PENALTY, PENALTY), band) for band in bands)
        boxes.append(((0, 0), (PENALTY, PENALTY), (tick, 1000)))
        prove(margin(parts, UPPER), boxes)
    assert 0 < UPPER - LOWER < Fraction("1.44e-31")
    display = 0.0031593187214122268
    assert Fraction(nextafter(display, 0)) < LOWER < UPPER < Fraction(display)
    print("All registered references and all fitted priors certified.")
    print("Unique minimum MSE on the decimal grid; continuous gap < 1.44e-31.")
    print("Smallest possible outward binary64 objective:", display)


if __name__ == "__main__":
    main()
