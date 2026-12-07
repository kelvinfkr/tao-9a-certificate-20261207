"""Find which C7 factor separations support side-book row pairs."""

from public_inputs import L, load_json


def side_books(art, cert):
    codes = load_json(art / "upstream/data/side_codes.json.gz")
    for k in range(3, 10):
        rows = [[L.index(c) for c in w] for w in codes[str(k)]]
        for i, j, a in cert["edits"][str(k)]:
            rows[i][j] = a
        yield rows


def column_masks(rows, n):
    width = len(rows[0])
    columns = [[0] * n for _ in range(width)]
    for i, row in enumerate(rows):
        for j, a in enumerate(row):
            columns[j][a] |= 1 << i
    return columns


def essential(books, separation):
    n = len(separation)
    needed = [[False] * n for _ in range(n)]
    for rows in books:
        width, universe = len(rows[0]), (1 << len(rows)) - 1
        columns = column_masks(rows, n)
        good = [[sum(bits[b] for b in range(n) if separation[a][b]) for a in range(n)]
                for bits in columns]
        for i, row in enumerate(rows):
            prefix = [universe]
            for j, a in enumerate(row):
                prefix.append(prefix[-1] & ~good[j][a])
            if prefix[-1] != 1 << i:
                raise ArithmeticError("baseline books contain a collision")
            suffix = universe
            for j in range(width - 1, -1, -1):
                a = row[j]
                only_here = prefix[j] & suffix & good[j][a]
                if only_here:
                    for b in range(n):
                        if not needed[a][b] and (columns[j][b] & only_here):
                            needed[a][b] = needed[b][a] = True
                suffix &= ~good[j][a]
    return needed


def preserves(books, separation):
    n = len(separation)
    for rows in books:
        universe = (1 << len(rows)) - 1
        good = [[sum(bits[b] for b in range(n) if separation[a][b]) for a in range(n)]
                for bits in column_masks(rows, n)]
        for i, row in enumerate(rows):
            bad = universe
            for j, a in enumerate(row):
                bad &= ~good[j][a]
            if bad != 1 << i:
                return False
    return True
