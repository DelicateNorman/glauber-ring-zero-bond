"""Make targeted changes to the first crossing and its preceding panels."""

import json
from copy import deepcopy
from panels import verify


def mutations(data):
    for mode in range(8):
        trial = deepcopy(data)
        row = next(p for p in trial if p[-1])
        if mode == 0:
            trial[0][0] = 0
        elif mode == 1:
            trial[0][1] = 2
        elif mode == 2:
            trial[0][2][0] = -10
        elif mode == 3:
            trial[0][3][0]["2"][1].pop()
        elif mode == 4:
            row[4] = []
        elif mode == 5:
            row[4][1][1][0] = 0
        elif mode == 6:
            row[4][2][1][-1] -= 1
        elif mode == 7:
            row[4][0][1][0] = 1
        try:
            verify(trial)
        except ValueError:
            print("rejected", mode)
        else:
            raise ArithmeticError(("accepted mutation", mode))


if __name__ == "__main__":
    with open("panels.json") as f:
        data = json.load(f)
    mutations(data)
