"""Exact two-way prefix matching for deterministic Bernoulli factories.

A factory is a tuple of rows (destination_on_0, destination_on_1).
State 0 is initial.  OUT0 and OUT1 are the two absorbing decisions.
No probabilities are used by Matcher. All table entries are Python integers.
"""
from collections import defaultdict
from itertools import product
from functools import lru_cache

OUT0, OUT1 = -1, -2


def step(machine, state, bit):
    return state if state < 0 else machine[state][bit]


def output(machine, bits):
    state = 0
    for ch in bits:
        state = step(machine, state, int(ch))
    return None if state >= 0 else int(state == OUT1)


def compile_machine(start, transition):
    """Build the reachable graph and merge states by stable refinement."""
    states = [start]
    index = {start: 0}
    rows = []
    for state in states:
        row = []
        for bit in (0, 1):
            dest = transition(state, bit)
            if dest in (OUT0, OUT1):
                row.append(dest)
            else:
                if dest not in index:
                    index[dest] = len(states)
                    states.append(dest)
                row.append(index[dest])
        rows.append(tuple(row))
    classes = [0] * len(states)
    while True:
        names = {}
        new = []
        for row in rows:
            pair = tuple(classes[s] if s >= 0 else s for s in row)
            new.append(names.setdefault(pair, len(names)))
        if classes == new:
            return tuple(names)
        classes = new


class Matcher:
    """One coupling, optimal at every depth. Bucket ranks start at zero.

    The source ordering within a layer is fixed by dictionary insertion
    order, then by input bit. Only the unmatched suffix of each bucket
    is extended. Each block stores an interval in the *uncut* destination.
    """
    def __init__(self, left, right):
        self.machines = (left, right)
        self.layers = [({(0, 0): 1}, {(0, 0): 1})]
        self.cuts = [{}]
        self.blocks = [None]
        self.offsets = [None]

    def extend(self):
        counts, blocks, offsets = [], [], []
        for machine, prev in zip(self.machines, self.layers[-1]):
            total, incoming, offset = {}, defaultdict(list), {}
            for src, size in prev.items():
                state, k = src
                for bit in (0, 1):
                    dst = step(machine, state, bit), k + bit
                    a = total.get(dst, 0)
                    offset[src, bit] = (dst, a)
                    incoming[dst].append((a, a + size, src, bit))
                    total[dst] = a + size
            counts.append(total)
            blocks.append(incoming)
            offsets.append(offset)
        cuts = {}
        for dst in list(counts[0]):
            if dst[0] < 0 and dst in counts[1]:
                cuts[dst] = size = min(c[dst] for c in counts)
                for c in counts:
                    c[dst] -= size
                    if not c[dst]:
                        del c[dst]
        self.cuts.append(cuts)
        self.layers.append(counts)
        self.blocks.append(blocks)
        self.offsets.append(offsets)

    def ensure(self, n):
        while len(self.layers) <= n:
            self.extend()

    def profile(self, n):
        """Counts for D_n, T_A,n and T_B,n, indexed by head count."""
        self.ensure(n)
        def histogram(side, live_only):
            v = [0] * (n + 1)
            for (s, k), count in self.layers[n][side].items():
                if s >= 0 or not live_only:
                    v[k] += count
            return v
        tail = histogram(0, False)
        assert tail == histogram(1, False)
        return tail, histogram(0, True), histogram(1, True)

    def unrank(self, side, n, key, rank):
        """Decode a pre-cut rank at depth n on the partner side."""
        rev = []
        for i in range(n, 0, -1):
            for a, b, src, bit in self.blocks[i][side][key]:
                if a <= rank < b:
                    rev.append(str(bit))
                    key = src
                    rank = rank - a + self.cuts[i - 1].get(key, 0)
                    break
            else:
                raise AssertionError("rank outside bucket")
        assert rank == 0 and key == (0, 0)
        return ''.join(reversed(rev))

    def map(self, bits, side=0):
        """Return (rewritten word, stopping depth), or None if still pending."""
        key, rank = (0, 0), 0
        for i, ch in enumerate(bits, 1):
            if ch not in '01':
                raise ValueError("a binary string is required")
            self.ensure(i)
            key, offset = self.offsets[i][side][key, int(ch)]
            rank += offset
            cut = self.cuts[i].get(key, 0)
            if rank < cut:
                prefix = self.unrank(1 - side, i, key, rank)
                return prefix + bits[i:], i
            rank -= cut
        return None


def first_change():
    """The six-periodic example. Sign is A's output minus B's."""
    signs = (1, 1, 0, -1, -1, 0)
    def build(side):
        def transition(state, bit):
            if state == ():
                return bit, 0
            first, j = state
            if bit == first:
                return first, (j + 1) % 6
            sign = (2 * first - 1) * signs[j]
            return OUT1 if sign == side else OUT0
        return compile_machine((), transition)
    return build(1), build(-1)


# Row j is the coefficient vector of (S^8 - B_j)/(x^2 + y^2), ordered by ones.
TAG_ROWS = ((1, 8, 27, 48, 27, 8, 1), (0, 8, 28, 48, 28, 8, 0))


@lru_cache(maxsize=1)
def block_data():
    words = [''.join(w) for w in product('01', repeat=8)]
    balanced = [w for w in words if w.count('1') == 4]
    loops = (set(balanced[:16]), set(balanced[:14]) | {'0' * 8, '1' * 8})
    successes = set(balanced[16:])
    selectors = {}
    for k in range(7):
        tags = [''.join(w) for w in product('01', repeat=10) if w.count('1') == k+2]
        start = 0
        for branch, row in enumerate(TAG_ROWS):
            for w in tags[start:start+row[k]]:
                selectors[w] = branch
            start += row[k]
        assert len(tags) >= start
    return words, selectors, loops, successes


def block_pair():
    """The square-root pair. The initial selector occupies ten bits."""
    _, selectors, loops, successes = block_data()
    def build(side):
        def transition(state, bit):
            branch, prefix = state
            w = prefix + str(bit)
            if branch is None:
                if len(w) < 10:
                    return None, w
                return (selectors[w], '') if w in selectors else OUT0
            if len(w) < 8:
                return branch, w
            if w in loops[branch]:
                return branch, ''
            return OUT1 if w in successes and branch == side else OUT0
        return compile_machine((None, ''), transition)
    return build(0), build(1)


@lru_cache(maxsize=1)
def switch_table():
    """Type-preserving bijection on (selector, last exit), independent of loops."""
    words, selectors, loops, _ = block_data()
    buckets = [defaultdict(list), defaultdict(list)]
    for tag, j in sorted(selectors.items()):
        for w in words:
            if w not in loops[1-j]:
                buckets[j][(tag+w).count('1')].append((tag, w))
    assert buckets[0].keys() == buckets[1].keys()
    table = {}
    for k, left in buckets[0].items():
        right = buckets[1][k]
        assert len(left) == len(right)
        for a, b in zip(left, right):
            table[a], table[b] = b, a
    return table


def regular_map(bits):
    """Involution for the square-root pair with regular stopping language.

    Read the second loop only on a successful first exit. The stopping
    decision needs finite state. Building the transformed word here uses
    the stored prefix and is not a claim about online output memory.
    """
    _, selectors, loops, successes = block_data()
    if len(bits) < 10:
        return None
    tag = bits[:10]
    if tag not in selectors:
        return bits, 10
    branch = selectors[tag]
    i = 10
    while i+8 <= len(bits) and bits[i:i+8] in loops[branch]:
        i += 8
    if i+8 > len(bits):
        return None
    hit = bits[i:i+8]
    if hit not in successes:
        return bits, i+8
    j = i+8
    while j+8 <= len(bits) and bits[j:j+8] in loops[1-branch]:
        j += 8
    if j+8 > len(bits):
        return None
    newtag, last = switch_table()[tag, bits[j:j+8]]
    dest = newtag + bits[i+8:j] + hit + bits[10:i] + last + bits[j+8:]
    return dest, j+8


def regular_stop():
    """DFA that decides when regular_map stops, without producing its output."""
    _, selectors, loops, successes = block_data()
    def transition(state, bit):
        stage, branch, prefix = state
        w = prefix + str(bit)
        if stage == 0:
            if len(w) < 10:
                return 0, None, w
            return (1, selectors[w], '') if w in selectors else OUT0
        if len(w) < 8:
            return stage, branch, w
        if w in loops[branch]:
            return stage, branch, ''
        if stage == 1 and w in successes:
            return 2, 1-branch, ''
        return OUT0
    return compile_machine((0, None, ''), transition)


def unequal_time():
    """A returns its first bit. B waits for a zero after that bit."""
    return ((OUT0, OUT1),), ((1, 2), (OUT0, 1), (OUT1, 2))


def ten_states():
    """An 8+2-state witness for the sharp fair-coin lower bound."""
    a = tuple((6 if i < 3 else OUT0, (i+1) % 6) for i in range(6))
    a += ((OUT1, 7), (OUT1, OUT0))
    b = ((OUT1, 1), (0, OUT0))
    return a, b


def tangent_pair():
    """A real point with opposite signs: x=3/2, y=-1/2."""
    loops = ({'00', '010', '100'}, {'1100', '010', '0000'})
    tags = {'0011': (0, 1, 2), '0101': (1, -1, 3),
            '0110': (1, 1, 2), '1001': (1, -1, 1)}
    def build(side):
        def transition(state, bit):
            if state[0] == 'select':
                w = state[1] + str(bit)
                if len(w) < 4:
                    return 'select', w
                return ('tag',) + tags[w] if w in tags else OUT0
            if state[0] == 'tag':
                _, branch, sign, left = state
                if not bit:
                    return OUT0
                if left > 1:
                    return 'tag', branch, sign, left - 1
                return 'block', branch, sign, ''
            _, branch, sign, prefix = state
            w = prefix + str(bit)
            if w in loops[branch]:
                return 'block', branch, sign, ''
            if len(w) < 4:
                return 'block', branch, sign, w
            return OUT1 if w == '1111' and sign == side else OUT0
        return compile_machine(('select', ''), transition)
    return build(1), build(-1)


def prepend(pair, word_length, repeat, advance):
    """A gate before both machines. Repeat, advance or return zero."""
    def build(machine):
        def transition(state, bit):
            if isinstance(state, int):
                return machine[state][bit]
            w = state + str(bit)
            if len(w) < word_length:
                return w
            if w in repeat:
                return ''
            return 0 if w in advance else OUT0
        return compile_machine('', transition)
    return tuple(build(m) for m in pair)


if __name__ == '__main__':
    import sys
    m = Matcher(*first_change())
    word = sys.argv[1] if len(sys.argv) > 1 else '111010001101'
    result = m.map(word)
    print("Input:", word)
    if result is None:
        print("Still pending. Supply a longer binary string.")
    else:
        dest, n = result
        print("Partner:", dest, "matched at depth", n)
        print("Inverse:", m.map(dest, 1)[0])

