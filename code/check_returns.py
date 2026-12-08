"""Enumerate all five-step walks starting with one fixed directed step."""
from fractions import Fraction as F


def enumerate_returns(d, n):
    origin = (0,)*d
    second = (1,) + (0,)*(d-1)
    total = bad = 0

    def visit(path, previous):
        nonlocal total, bad
        if len(path) == 6:
            total += 1
            bad += len(set(path)) < 6
            return
        point = path[-1]
        for direction in range(d):
            if direction == previous:
                continue
            for colour in range(n):
                if colour != point[direction]:
                    new = point[:direction] + (colour,) + point[direction+1:]
                    visit(path+[new], direction)
    visit([origin, second], 0)
    return F(bad, total)


for d in (3, 4, 7):
    for n in (3, 4, 5):
        observed = enumerate_returns(d, n)
        predicted = F(2, ((d-1)*(n-1))**2) + F(n-3, ((d-1)*(n-1))**3)
        assert observed == predicted
        print(d, n, observed)
