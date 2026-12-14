"""64-Maze Blitz solver: exact shortest paths for a batch of grid mazes.

Two engines, chosen per maze by the junction fraction of its open cells
(computed with big-integer bitboard masks):

- Open mazes: bidirectional BFS where each frontier is one big integer
  over a wall-padded grid, expanded by four shifts, alternating sides.
- Corridor mazes (few junctions): Dijkstra over junction tokens on a
  flat padded byte grid. A token walks each forced corridor from its
  junction (long straight runs are jumped at C speed, stopping at the
  first side opening), so a serpentine maze costs a handful of tokens
  instead of one BFS level per cell. Visited corridor cells are walled
  off in place; junction cells stay open until their token is popped,
  so the smallest distance to a junction always wins.

Reads the batch from /input/<id>.in and writes one answer per maze
(fewest steps, or -1) to /output/<id>.out.
"""

import os
import sys
from heapq import heappop, heappush

# Byte translation: open cells ('.', 'S', 'E') -> '1', everything else '0',
# so a padded maze becomes a binary string whose integer value is the
# open-cell bitboard (mirrored, which preserves adjacency).
_TABLE = bytes(49 if c in (46, 83, 69) else 48 for c in range(256))
_WALL = 35  # '#'
_JUNC = 74  # 'J': junction cell with a token in the heap


def _bitboard(rows, c_count, s_pos, e_pos):
    """Return (open_bits, width, start_bit, exit_bit, junction_fraction)."""
    width = c_count + 2
    pad = b"0" * width
    parts = [pad]
    append = parts.append
    for row in rows:
        append(b"0" + row.translate(_TABLE) + b"0")
    append(pad)
    joined = b"".join(parts)
    open_bits = int(joined, 2)
    total = len(joined)
    start_bit = 1 << (total - 1 - ((s_pos[0] + 1) * width + 1 + s_pos[1]))
    exit_bit = 1 << (total - 1 - ((e_pos[0] + 1) * width + 1 + e_pos[1]))
    # Neighbour indicators: bit i of each mask says the open cell at i has
    # an open neighbour in one of the four directions.
    a = (open_bits << 1) & open_bits
    b = (open_bits >> 1) & open_bits
    c = (open_bits << width) & open_bits
    d = (open_bits >> width) & open_bits
    junction = (a & b & c) | (a & b & d) | (a & c & d) | (b & c & d)
    open_count = open_bits.bit_count()
    frac = junction.bit_count() / open_count if open_count else 0.0
    return open_bits, width, start_bit, exit_bit, frac, junction, total


def _solve_bitboard(open_bits, width, start_bit, exit_bit):
    """Bidirectional BFS over big-integer frontiers, alternating sides."""
    frontier_a = start_bit
    frontier_b = exit_bit
    visited_a = start_bit
    visited_b = exit_bit
    avail_a = open_bits ^ start_bit
    avail_b = open_bits ^ exit_bit
    dist_a = 0
    dist_b = 0
    while frontier_a and frontier_b:
        f = frontier_a
        new = ((f << 1) | (f >> 1) | (f << width) | (f >> width)) & avail_a
        dist_a += 1
        if new & visited_b:
            return dist_a + dist_b
        visited_a |= new
        avail_a ^= new
        frontier_a = new
        if not frontier_a:
            break
        f = frontier_b
        new = ((f << 1) | (f >> 1) | (f << width) | (f >> width)) & avail_b
        dist_b += 1
        if new & visited_a:
            return dist_a + dist_b
        visited_b |= new
        avail_b ^= new
        frontier_b = new
    return -1


def _first_opening(seg):
    """Index of first non-wall byte in seg, or -1."""
    stripped = seg.lstrip(b"#")
    if not stripped:
        return -1
    return len(seg) - len(stripped)


def _last_opening(seg):
    """Index of last non-wall byte in seg, or -1."""
    stripped = seg.rstrip(b"#")
    if not stripped:
        return -1
    return len(stripped) - 1


def _walk_branch(grid, width, pos, dist, target, heap):
    """Walk one forced corridor starting at cell pos (distance dist).

    The cell behind pos is already walled off. Pushes a token for the
    junction cell the corridor ends at, or for the target if the corridor
    reaches it; a dead end pushes nothing. Corridor cells traversed are
    walled off, except a junction or target cell, which stays open so a
    shorter token for it can still win.
    """
    while True:
        if grid[pos] == _JUNC:
            heappush(heap, (dist, pos))
            return
        # Open neighbours of pos, excluding the walled cell behind.
        nxt = -1
        count = 0
        target_adjacent = False
        for nb in (pos - 1, pos + 1, pos - width, pos + width):
            if grid[nb] != _WALL:
                if nb == target:
                    target_adjacent = True
                else:
                    nxt = nb
                count += 1
        if target_adjacent and count == 1:
            heappush(heap, (dist + 1, target))
            grid[pos] = _WALL
            return
        if count == 0:
            grid[pos] = _WALL
            return
        if count > 1:
            grid[pos] = _JUNC
            heappush(heap, (dist, pos))
            return
        step = nxt - pos
        if step == 1:
            wall = grid.find(_WALL, pos + 1)
            end = wall - 1
            if end - pos > 4:
                if pos < target <= end:
                    heappush(heap, (dist + (target - pos), target))
                    grid[pos:target] = b"#" * (target - pos)
                    return
                jump = end
                jcell = grid.find(_JUNC, pos + 1, end + 1)
                if jcell >= 0:
                    jump = jcell
                for off in (-width, width):
                    seg = bytes(grid[pos + 1 + off:end + 1 + off])
                    idx = _first_opening(seg)
                    if idx >= 0 and pos + 1 + idx < jump:
                        jump = pos + 1 + idx
                if jump == end and jcell < 0:
                    # Straight run into a dead end (side openings were
                    # checked along the whole run; the end cell itself
                    # may still turn, so only discard if it cannot).
                    if grid[end - width] == _WALL and grid[end + width] == _WALL:
                        grid[pos:end + 1] = b"#" * (end + 1 - pos)
                        return
                    jump = end
                    grid[pos:jump] = b"#" * (jump - pos)
                    dist += jump - pos
                    pos = jump
                    continue
                grid[pos:jump] = b"#" * (jump - pos)
                grid[jump] = _JUNC
                heappush(heap, (dist + (jump - pos), jump))
                return
        elif step == -1:
            row_start = pos - (pos % width)
            wall = grid.rfind(_WALL, row_start, pos)
            end = wall + 1
            if pos - end > 4:
                if end <= target < pos:
                    heappush(heap, (dist + (pos - target), target))
                    grid[target + 1:pos + 1] = b"#" * (pos - target)
                    return
                jump = end
                jcell = grid.rfind(_JUNC, end, pos)
                if jcell >= 0:
                    jump = jcell
                for off in (-width, width):
                    seg = bytes(grid[end + off:pos + off])
                    idx = _last_opening(seg)
                    if idx >= 0 and end + idx > jump:
                        jump = end + idx
                if jump == end and jcell < 0:
                    if grid[end - width] == _WALL and grid[end + width] == _WALL:
                        grid[end:pos + 1] = b"#" * (pos + 1 - end)
                        return
                    grid[jump + 1:pos + 1] = b"#" * (pos - jump)
                    dist += pos - jump
                    pos = jump
                    continue
                grid[jump + 1:pos + 1] = b"#" * (pos - jump)
                grid[jump] = _JUNC
                heappush(heap, (dist + (pos - jump), jump))
                return
        elif step == width:
            col = pos % width
            column = bytes(grid[col::width])
            here = pos // width
            wall = column.find(_WALL, here + 1)
            end_row = wall - 1
            if end_row - here > 4:
                if target % width == col and here < target // width <= end_row:
                    heappush(heap, (dist + (target // width - here), target))
                    for r in range(here, target // width):
                        grid[r * width + col] = _WALL
                    return
                jump_row = end_row
                jrow = column.find(_JUNC, here + 1, end_row + 1)
                if jrow >= 0:
                    jump_row = jrow
                for off in (-1, 1):
                    seg = bytes(grid[col + off::width])[here + 1:end_row + 1]
                    idx = _first_opening(seg)
                    if idx >= 0 and here + 1 + idx < jump_row:
                        jump_row = here + 1 + idx
                if jump_row == end_row and jrow < 0:
                    end = end_row * width + col
                    if grid[end - 1] == _WALL and grid[end + 1] == _WALL:
                        for r in range(here, end_row + 1):
                            grid[r * width + col] = _WALL
                        return
                    for r in range(here, end_row):
                        grid[r * width + col] = _WALL
                    dist += end_row - here
                    pos = end
                    continue
                for r in range(here, jump_row):
                    grid[r * width + col] = _WALL
                grid[jump_row * width + col] = _JUNC
                heappush(heap, (dist + (jump_row - here), jump_row * width + col))
                return
        elif step == -width:
            col = pos % width
            column = bytes(grid[col::width])
            here = pos // width
            wall = column.rfind(_WALL, 0, here)
            end_row = wall + 1
            if here - end_row > 4:
                if target % width == col and end_row <= target // width < here:
                    heappush(heap, (dist + (here - target // width), target))
                    for r in range(target // width + 1, here + 1):
                        grid[r * width + col] = _WALL
                    return
                jump_row = end_row
                jrow = column.rfind(_JUNC, end_row, here)
                if jrow >= 0:
                    jump_row = jrow
                for off in (-1, 1):
                    seg = bytes(grid[col + off::width])[end_row:here]
                    idx = _last_opening(seg)
                    if idx >= 0 and end_row + idx > jump_row:
                        jump_row = end_row + idx
                if jump_row == end_row and jrow < 0:
                    end = end_row * width + col
                    if grid[end - 1] == _WALL and grid[end + 1] == _WALL:
                        for r in range(end_row, here + 1):
                            grid[r * width + col] = _WALL
                        return
                    for r in range(end_row + 1, here + 1):
                        grid[r * width + col] = _WALL
                    dist += here - end_row
                    pos = end
                    continue
                for r in range(jump_row + 1, here + 1):
                    grid[r * width + col] = _WALL
                grid[jump_row * width + col] = _JUNC
                heappush(heap, (dist + (here - jump_row), jump_row * width + col))
                return
        grid[pos] = _WALL
        pos = nxt
        dist += 1


def _solve_token(rows, r_count, c_count, s_pos, e_pos, junction, total):
    """Junction-token Dijkstra for near-junction-free corridor mazes.

    Original junction cells (degree >= 3) are pre-marked from the
    bitboard mask, so a corridor walk never traverses through a junction
    whose other branches might reach it more cheaply.
    """
    width = c_count + 2
    grid = bytearray(b"#" * ((r_count + 2) * width))
    for i, row in enumerate(rows):
        base = (i + 1) * width + 1
        grid[base:base + c_count] = row
    start = (s_pos[0] + 1) * width + 1 + s_pos[1]
    target = (e_pos[0] + 1) * width + 1 + e_pos[1]
    mask = junction
    while mask:
        lsb = mask & -mask
        grid[total - lsb.bit_length()] = _JUNC
        mask ^= lsb
    if grid[start] == _JUNC:
        grid[start] = 83
    heap = [(0, start)]
    while heap:
        dist, pos = heappop(heap)
        if pos == target:
            return dist
        if grid[pos] == _WALL:
            continue  # a shorter token already expanded this junction
        grid[pos] = _WALL
        for nb in (pos - 1, pos + 1, pos - width, pos + width):
            if grid[nb] != _WALL:
                if nb == target:
                    heappush(heap, (dist + 1, target))
                else:
                    _walk_branch(grid, width, nb, dist + 1, target, heap)
    return -1


def _walk_lone(grid, width, pos, dist, target):
    """Walk a lone BFS frontier cell along its corridor.

    Returns (answer, None, None) when decided, or (None, pos, dist) at a
    junction cell to expand as a normal BFS level. The current cell is
    already walled off in grid.
    """
    while True:
        nxt = -1
        count = 0
        for nb in (pos - 1, pos + 1, pos - width, pos + width):
            if grid[nb] != _WALL:
                if nb == target:
                    return dist + 1, None, None
                nxt = nb
                count += 1
        if count == 0:
            return -1, None, None
        if count > 1:
            return None, pos, dist
        step = nxt - pos
        if step == 1:
            wall = grid.find(_WALL, pos + 1)
            end = wall - 1
            if end - pos > 4:
                if pos < target <= end:
                    return dist + (target - pos), None, None
                jump = end
                for off in (-width, width):
                    seg = bytes(grid[pos + 1 + off:end + 1 + off])
                    idx = _first_opening(seg)
                    if idx >= 0 and pos + 1 + idx < jump:
                        jump = pos + 1 + idx
                grid[pos + 1:jump + 1] = b"#" * (jump - pos)
                dist += jump - pos
                pos = jump
                continue
        elif step == -1:
            row_start = pos - (pos % width)
            wall = grid.rfind(_WALL, row_start, pos)
            end = wall + 1
            if pos - end > 4:
                if end <= target < pos:
                    return dist + (pos - target), None, None
                jump = end
                for off in (-width, width):
                    seg = bytes(grid[end + off:pos + off])
                    idx = _last_opening(seg)
                    if idx >= 0 and end + idx > jump:
                        jump = end + idx
                grid[jump:pos] = b"#" * (pos - jump)
                dist += pos - jump
                pos = jump
                continue
        elif step == width:
            col = pos % width
            column = bytes(grid[col::width])
            here = pos // width
            wall = column.find(_WALL, here + 1)
            end_row = wall - 1
            if end_row - here > 4:
                if target % width == col and here < target // width <= end_row:
                    return dist + (target // width - here), None, None
                jump_row = end_row
                for off in (-1, 1):
                    seg = bytes(grid[col + off::width])[here + 1:end_row + 1]
                    idx = _first_opening(seg)
                    if idx >= 0 and here + 1 + idx < jump_row:
                        jump_row = here + 1 + idx
                for r in range(here + 1, jump_row + 1):
                    grid[r * width + col] = _WALL
                dist += jump_row - here
                pos = jump_row * width + col
                continue
        elif step == -width:
            col = pos % width
            column = bytes(grid[col::width])
            here = pos // width
            wall = column.rfind(_WALL, 0, here)
            end_row = wall + 1
            if here - end_row > 4:
                if target % width == col and end_row <= target // width < here:
                    return dist + (here - target // width), None, None
                jump_row = end_row
                for off in (-1, 1):
                    seg = bytes(grid[col + off::width])[end_row:here]
                    idx = _last_opening(seg)
                    if idx >= 0 and end_row + idx > jump_row:
                        jump_row = end_row + idx
                for r in range(jump_row, here):
                    grid[r * width + col] = _WALL
                dist += here - jump_row
                pos = jump_row * width + col
                continue
        grid[nxt] = _WALL
        pos = nxt
        dist += 1


def _solve_corridor(rows, r_count, c_count, s_pos, e_pos):
    """Flat-grid BFS with corridor walking for junction-poor mazes."""
    width = c_count + 2
    grid = bytearray(b"#" * ((r_count + 2) * width))
    for i, row in enumerate(rows):
        base = (i + 1) * width + 1
        grid[base:base + c_count] = row
    start = (s_pos[0] + 1) * width + 1 + s_pos[1]
    target = (e_pos[0] + 1) * width + 1 + e_pos[1]
    grid[start] = _WALL
    frontier = [start]
    dist = 0
    while frontier:
        if len(frontier) == 1:
            answer, pos, dist = _walk_lone(grid, width, frontier[0], dist, target)
            if answer is not None:
                return answer
            frontier = [pos]
        nxt_frontier = []
        append = nxt_frontier.append
        for pos in frontier:
            for nb in (pos - 1, pos + 1, pos - width, pos + width):
                if grid[nb] != _WALL:
                    if nb == target:
                        return dist + 1
                    grid[nb] = _WALL
                    append(nb)
        frontier = nxt_frontier
        dist += 1
    return -1


def solve_batch(data):
    tokens = data.split()
    if not tokens:
        return []
    pos = 0
    t_count = int(tokens[pos])
    pos += 1
    answers = []
    for _ in range(t_count):
        r_count = int(tokens[pos])
        c_count = int(tokens[pos + 1])
        pos += 2
        rows = tokens[pos:pos + r_count]
        pos += r_count
        s_pos = e_pos = None
        for i, row in enumerate(rows):
            j = row.find(83)  # 'S'
            if j >= 0:
                s_pos = (i, j)
            j = row.find(69)  # 'E'
            if j >= 0:
                e_pos = (i, j)
        open_bits, width, start_bit, exit_bit, frac, junction, total = _bitboard(
            rows, c_count, s_pos, e_pos)
        if frac < 0.02:
            answers.append(_solve_token(
                rows, r_count, c_count, s_pos, e_pos, junction, total))
        elif frac < 0.35:
            answers.append(_solve_corridor(rows, r_count, c_count, s_pos, e_pos))
        else:
            answers.append(_solve_bitboard(open_bits, width, start_bit, exit_bit))
    return answers


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out = "\n".join(str(a) for a in solve_batch(data)) + "\n"
        stem = name.rsplit(".", 1)[0]
        with open("/output/" + stem + ".out", "w") as fh:
            fh.write(out)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write("\n".join(str(a) for a in solve_batch(data)) + "\n")


if __name__ == "__main__":
    main()
