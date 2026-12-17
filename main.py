"""Fastest maze shortest-path solver.

Reads every maze in the single /input/<id>.in file (mazes separated by one
blank line) and writes one answer per maze to /output/<id>.out: the number
of moves in a shortest S-to-E path, or -1 when E cannot be reached.

Three exact searches share the work, picked per maze by size and wall
density, because no single one wins on every maze shape:

* A* with a Manhattan heuristic and a bucket queue (f = g + h only ever
  stays put or jumps by 2, so buckets replace a heap). It walks almost
  straight to the exit on open grids, pillar lattices, random walls and
  looped mazes. A pop cap stops it wasting time on mazes where the
  heuristic misleads (sealed exits, near-percolation walls).
* Bit-parallel breadth-first search: the whole grid is one Python int,
  one bit per cell, and a frontier expands with four shifts and an AND,
  all in C. It wins when the path is short relative to the grid.
* Bidirectional breadth-first search over a flat bytearray, expanding the
  smaller frontier. It wins on perfect mazes and long corridors, where
  the path is tens of thousands of moves, and it proves "no path" fast
  when one side is sealed into a small region.

Every search is exact; the caps only decide when to hand over to the next
search, never the answer.
"""

import heapq
import os

# Byte values used in the flat grid.
WALL = 35       # '#'
OPEN = 46       # '.'
START = 83      # 'S'
EXIT = 69       # 'E'
FROM_START = 97  # 'a', visited by the start side of bidirectional BFS
FROM_EXIT = 98   # 'b', visited by the exit side

# Translation table turning maze bytes into a '0'/'1' string for int(..., 2):
# open cells become 1, walls and row breaks become 0. The row break bit
# pads each row, so a horizontal shift can never wrap into the next row.
BIT_TABLE = bytes(49 if byte in (OPEN, START, EXIT) else 48
                  for byte in range(256))


def solve_bit_parallel(maze, stride, start, exit_, manhattan, level_cap):
    """Breadth-first search with the grid packed into one big int.

    Returns the distance, -1 for no path, or None when the level cap is
    hit and the caller should fall back to another search.
    """
    total = len(maze)
    # Orient the bits so the exit sits at a low bit position: testing the
    # frontier against the exit bit is then a cheap small-int AND.
    # Reversing the bytes rotates the grid 180 degrees, which keeps every
    # adjacency (and the row padding) intact.
    if exit_ < total // 2:
        maze = maze[::-1]
        start_bit = start
        exit_bit = exit_
    else:
        start_bit = total - 1 - start
        exit_bit = total - 1 - exit_

    unvisited = int(maze.translate(BIT_TABLE), 2)
    frontier = 1 << start_bit
    exit_mask = 1 << exit_bit
    unvisited ^= frontier

    distance = 0
    while frontier:
        distance += 1
        if distance > level_cap:
            return None
        frontier = ((frontier << 1) | (frontier >> 1)
                    | (frontier << stride) | (frontier >> stride)) & unvisited
        # The exit cannot be reached before the Manhattan distance, and
        # the grid is bipartite, so the distance has Manhattan's parity.
        if (distance >= manhattan
                and (distance - manhattan) % 2 == 0
                and frontier & exit_mask):
            return distance
        unvisited ^= frontier
    return -1


def solve_bidirectional(maze, stride, start, exit_):
    """Bidirectional BFS on a flat bytearray, smaller frontier first.

    The grid keeps its row breaks, which are not OPEN, so left and right
    neighbours at a row edge land on a row break instead of wrapping. One
    padding row at each end stops the up/down neighbours leaving the
    array. Each side paints the cells it visits with its own mark and
    records their distance, so a meeting candidate is exact; the search
    stops once both frontier depths prove no shorter meeting exists.
    The two sides are written out in full rather than through a shared
    helper: on a serpentine the frontier is one cell for tens of
    thousands of levels, and per-level overhead is the whole cost.
    """
    grid = bytearray(b'#' * stride + maze + b'#' * stride)
    start += stride
    exit_ += stride
    grid[start] = FROM_START
    grid[exit_] = FROM_EXIT
    depth_of = [0] * len(grid)

    frontier_start = [start]
    frontier_exit = [exit_]
    depth_start = 0
    depth_exit = 0
    best = -1

    while frontier_start and frontier_exit:
        if best >= 0 and depth_start + depth_exit + 1 >= best:
            return best
        if len(frontier_start) <= len(frontier_exit):
            depth_start += 1
            nxt = []
            append = nxt.append
            for pos in frontier_start:
                neighbour = pos - 1
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_START
                    depth_of[neighbour] = depth_start
                    append(neighbour)
                elif cell == FROM_EXIT:
                    candidate = depth_start + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
                neighbour = pos + 1
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_START
                    depth_of[neighbour] = depth_start
                    append(neighbour)
                elif cell == FROM_EXIT:
                    candidate = depth_start + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
                neighbour = pos - stride
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_START
                    depth_of[neighbour] = depth_start
                    append(neighbour)
                elif cell == FROM_EXIT:
                    candidate = depth_start + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
                neighbour = pos + stride
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_START
                    depth_of[neighbour] = depth_start
                    append(neighbour)
                elif cell == FROM_EXIT:
                    candidate = depth_start + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
            frontier_start = nxt
        else:
            depth_exit += 1
            nxt = []
            append = nxt.append
            for pos in frontier_exit:
                neighbour = pos - 1
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_EXIT
                    depth_of[neighbour] = depth_exit
                    append(neighbour)
                elif cell == FROM_START:
                    candidate = depth_exit + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
                neighbour = pos + 1
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_EXIT
                    depth_of[neighbour] = depth_exit
                    append(neighbour)
                elif cell == FROM_START:
                    candidate = depth_exit + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
                neighbour = pos - stride
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_EXIT
                    depth_of[neighbour] = depth_exit
                    append(neighbour)
                elif cell == FROM_START:
                    candidate = depth_exit + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
                neighbour = pos + stride
                cell = grid[neighbour]
                if cell == OPEN:
                    grid[neighbour] = FROM_EXIT
                    depth_of[neighbour] = depth_exit
                    append(neighbour)
                elif cell == FROM_START:
                    candidate = depth_exit + depth_of[neighbour]
                    if best < 0 or candidate < best:
                        best = candidate
            frontier_exit = nxt
    return best


def solve_astar(maze, stride, start, exit_, pop_cap):
    """A* with a Manhattan heuristic and a bucket queue.

    A step toward the exit keeps f = g + h unchanged and a step away
    raises it by 2, so bucket index (f - manhattan) // 2 is either the
    current bucket or the next one; no heap is needed. Buckets are stacks,
    which makes equal-f cells expand depth-first toward the exit. A cell
    may be pushed again with a smaller g, so distances are kept and a
    cell is closed only when popped. Returns None when the pop cap is
    hit and the caller should fall back to another search.
    """
    grid = bytearray(b'#' * stride + maze + b'#' * stride)
    start += stride
    exit_ += stride
    start_row, start_col = divmod(start, stride)
    exit_row, exit_col = divmod(exit_, stride)

    distance = [-1] * len(grid)
    distance[start] = 0
    buckets = [[] for _ in range(64)]
    buckets[0].append((start, 0, start_row, start_col))
    bucket_count = 64
    current = 0
    pops = 0

    while current < bucket_count:
        bucket = buckets[current]
        while bucket:
            pos, g, row, col = bucket.pop()
            if grid[pos] == WALL:
                continue
            if pos == exit_:
                return g
            grid[pos] = WALL
            pops += 1
            if pops > pop_cap:
                return None
            next_g = g + 1

            neighbour = pos - 1
            if grid[neighbour] == OPEN or neighbour == exit_:
                if distance[neighbour] < 0 or next_g < distance[neighbour]:
                    distance[neighbour] = next_g
                    index = current if col > exit_col else current + 1
                    if index >= bucket_count:
                        buckets.extend([] for _ in range(index - bucket_count + 64))
                        bucket_count = len(buckets)
                    buckets[index].append((neighbour, next_g, row, col - 1))
            neighbour = pos + 1
            if grid[neighbour] == OPEN or neighbour == exit_:
                if distance[neighbour] < 0 or next_g < distance[neighbour]:
                    distance[neighbour] = next_g
                    index = current if col < exit_col else current + 1
                    if index >= bucket_count:
                        buckets.extend([] for _ in range(index - bucket_count + 64))
                        bucket_count = len(buckets)
                    buckets[index].append((neighbour, next_g, row, col + 1))
            neighbour = pos - stride
            if grid[neighbour] == OPEN or neighbour == exit_:
                if distance[neighbour] < 0 or next_g < distance[neighbour]:
                    distance[neighbour] = next_g
                    index = current if row > exit_row else current + 1
                    if index >= bucket_count:
                        buckets.extend([] for _ in range(index - bucket_count + 64))
                        bucket_count = len(buckets)
                    buckets[index].append((neighbour, next_g, row - 1, col))
            neighbour = pos + stride
            if grid[neighbour] == OPEN or neighbour == exit_:
                if distance[neighbour] < 0 or next_g < distance[neighbour]:
                    distance[neighbour] = next_g
                    index = current if row < exit_row else current + 1
                    if index >= bucket_count:
                        buckets.extend([] for _ in range(index - bucket_count + 64))
                        bucket_count = len(buckets)
                    buckets[index].append((neighbour, next_g, row + 1, col))
        current += 1
    return -1


def solve_astar_heap(maze, stride, start, exit_, pop_cap):
    """A* with a heap, for sparse mazes built from long straight walls.

    Rooms with doors, a wall line with one gap and a walled rectangle
    with one door all mislead the bucket queue's depth-first tie-breaking
    into exploring whole rooms, while a heap ordered by (f, -g) heads
    through the gap. The heap costs more per pop, so this runs only
    where long walls say the maze is structured that way, and the pop
    cap hands sealed exits over to the bit-parallel search.
    """
    grid = bytearray(b'#' * stride + maze + b'#' * stride)
    start += stride
    exit_ += stride
    start_row, start_col = divmod(start, stride)
    exit_row, exit_col = divmod(exit_, stride)
    manhattan = abs(start_row - exit_row) + abs(start_col - exit_col)

    distance = [-1] * len(grid)
    distance[start] = 0
    heap = [(manhattan, 0, start)]
    push = heapq.heappush
    pop = heapq.heappop
    pops = 0

    while heap:
        f, negative_g, pos = pop(heap)
        g = -negative_g
        if grid[pos] == WALL:
            continue
        if pos == exit_:
            return g
        grid[pos] = WALL
        pops += 1
        if pops > pop_cap:
            return None
        row, col = divmod(pos, stride)
        h = f - g
        next_g = g + 1

        neighbour = pos - 1
        if grid[neighbour] == OPEN or neighbour == exit_:
            if distance[neighbour] < 0 or next_g < distance[neighbour]:
                distance[neighbour] = next_g
                next_h = h - 1 if col > exit_col else h + 1
                push(heap, (next_g + next_h, -next_g, neighbour))
        neighbour = pos + 1
        if grid[neighbour] == OPEN or neighbour == exit_:
            if distance[neighbour] < 0 or next_g < distance[neighbour]:
                distance[neighbour] = next_g
                next_h = h - 1 if col < exit_col else h + 1
                push(heap, (next_g + next_h, -next_g, neighbour))
        neighbour = pos - stride
        if grid[neighbour] == OPEN or neighbour == exit_:
            if distance[neighbour] < 0 or next_g < distance[neighbour]:
                distance[neighbour] = next_g
                next_h = h - 1 if row > exit_row else h + 1
                push(heap, (next_g + next_h, -next_g, neighbour))
        neighbour = pos + stride
        if grid[neighbour] == OPEN or neighbour == exit_:
            if distance[neighbour] < 0 or next_g < distance[neighbour]:
                distance[neighbour] = next_g
                next_h = h - 1 if row < exit_row else h + 1
                push(heap, (next_g + next_h, -next_g, neighbour))
    return -1


def has_long_walls(maze, stride, rows, cols):
    """True when a sparse maze is built from long straight walls.

    A run of 24 walls in an interior row (border rows excluded, since a
    wall border is common) or a column that is mostly wall marks rooms,
    wall lines and walled rectangles; random sparse walls have neither.
    """
    interior = maze[stride:-stride] if rows > 2 else maze
    if b'#' * 24 in interior:
        return True
    for col in range(cols):
        if maze[col::stride].count(b'#') * 2 > rows:
            return True
    return False


def solve_maze(maze):
    """Pick a search for one maze (bytes, rows joined by newlines)."""
    if not maze.endswith(b'\n'):
        maze += b'\n'
    stride = maze.find(b'\n') + 1
    cols = stride - 1
    rows = len(maze) // stride
    cells = rows * cols
    start = maze.find(START)
    exit_ = maze.find(EXIT)
    start_row, start_col = divmod(start, stride)
    exit_row, exit_col = divmod(exit_, stride)
    manhattan = abs(start_row - exit_row) + abs(start_col - exit_col)

    if manhattan == 1:
        return 1
    walls = maze.count(b'#')
    if walls == 0:
        return manhattan

    if cells <= 4000:
        # Small mazes: bit-parallel levels are tiny ints, unless the maze
        # is a long thin corridor whose path dwarfs its width.
        answer = solve_bit_parallel(maze, stride, start, exit_,
                                     manhattan, level_cap=1000)
        if answer is not None:
            return answer
        return solve_bidirectional(maze, stride, start, exit_)

    if walls * 100 > cells * 43:
        # Perfect mazes, serpentines and dense walls: paths run to tens of
        # thousands of moves, so per-level searches lose to per-cell ones.
        return solve_bidirectional(maze, stride, start, exit_)

    if walls * 100 <= cells * 10 and has_long_walls(maze, stride, rows, cols):
        answer = solve_astar_heap(maze, stride, start, exit_,
                                  pop_cap=cells // 18)
    else:
        answer = solve_astar(maze, stride, start, exit_, pop_cap=cells // 9)
    if answer is not None:
        return answer

    # A* was misled. On sparse grids the path is still near-Manhattan, so
    # bit-parallel levels finish quickly; on denser grids bidirectional
    # BFS is the safer exact search (it also settles sealed exits fast).
    if walls * 100 <= cells * 20:
        answer = solve_bit_parallel(maze, stride, start, exit_,
                                     manhattan, level_cap=manhattan + 800)
        if answer is not None:
            return answer
    return solve_bidirectional(maze, stride, start, exit_)


def main():
    input_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    output_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = [entry for entry in os.listdir(input_dir)
            if entry.endswith('.in')][0]
    with open(os.path.join(input_dir, name), 'rb') as handle:
        data = handle.read()
    answers = [str(solve_maze(maze))
               for maze in data.rstrip(b'\n').split(b'\n\n')]
    output_name = name[:-3] + '.out'
    with open(os.path.join(output_dir, output_name), 'w') as handle:
        handle.write('\n'.join(answers) + '\n')


if __name__ == '__main__':
    main()
