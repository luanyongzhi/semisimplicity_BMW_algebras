"""Verify that a shortest nonzero mixed sandwich in completed F4 cannot exist.

Run with Python 3.9+ and assertions enabled.  Number the nodes 0--1==2--3.
We assume all Coxeter braid relations and Chen's local cup relations, with
relation (14) on the four-edge.  The argument also works if each three-edge
is given the stronger usual BMW relations.  The matrices below only enumerate
the Coxeter group.  Parameter-independent reductions justify each discard.

A sandwich is E_s X_w E_t, with s in {0,1}, t in {2,3}.  Cups are polynomials
in invertible braids. A shortest nonzero sandwich can be taken to have only
positive braid letters: expand inverses by X_i^-1 = X_i + m_i - m_i E_i.
Any inserted cup leaves a shorter mixed sandwich on one side. Likewise the
quadratic shortens a doubled letter, so the Coxeter deletion and word theorems
allow reduced words and arbitrary choices of reduced expression.

On an odd edge use x=X_s,y=X_i,E=E_s,F=E_i. The local relations imply
E y x = y x F and E y x E=E, hence F E=(yx)^-1 E. By reversal E F=E y^-1 x^-1.
Thus E y=E F x - m E + m E F, and E y x=E F + m l (E F E - E).
At length zero start with E_1 E_2=0. If G is an opposite cup commuting
with E and F G=0, then E G=yx F E G=yx F G E=0. Propagate on either side.
At every positive length, matching or commuting endpoint letters shorten.
A prefix i s with i adjacent to s shortens by the preceding identity on a
three-edge, or E_s X_i X_s=v_s^-1 E_s X_i^-1 on the four-edge. The latter
follows from the four-braid, the longest-word cup eigenvalue and X_s E_s.
Reversed statements hold for suffixes. Finally a leading odd neighbor i
forces the changed pair (i, s times the remaining word), by the E y formula.
This implication allows deletion if the changed triple has been excluded.
"""

from collections import deque

NODES = range(4)
LEFT = (0, 1)
RIGHT = (2, 3)
CARTAN = (
    (2, -1, 0, 0),
    (-1, 2, -2, 0),
    (0, -1, 2, -1),
    (0, 0, -1, 2),
)
IDENTITY = tuple(int(i == j) for i in NODES for j in NODES)


def prepend(i, w):
    """Multiply a root-coordinate matrix by the simple reflection on the left."""
    result = list(w)
    for j in NODES:
        result[4*i+j] -= sum(CARTAN[i][k]*w[4*k+j] for k in NODES)
    return tuple(result)


def append(w, i):
    """Multiply on the right."""
    return tuple(w[4*s+t] - w[4*s+i]*CARTAN[i][t] for s in NODES for t in NODES)


def reduced_words():
    words = {IDENTITY: ""}
    queue = deque([IDENTITY])
    while queue:
        w = queue.popleft()
        for i in NODES:
            v = append(w, i)
            if v not in words:
                words[v] = words[w] + str(i)
                queue.append(v)
    assert len(words) == 1152
    assert max(map(len, words.values())) == 24
    return words


def shortened(s, w, t, length):
    k = length[w]
    for i in NODES:
        left, right = prepend(i, w), append(w, i)
        if length[left] == k-1:
            if abs(i-s) != 1 or length[prepend(s, left)] == k-2:
                return True
        if length[right] == k-1:
            if abs(i-t) != 1 or length[append(right, t)] == k-2:
                return True
    return False


def implications(s, w, t, length):
    i, j = 1-s, 5-t    # odd neighbors of the two endpoints
    if length[prepend(i, w)] == length[w]-1:
        yield i, prepend(s, prepend(i, w)), t
    if length[append(w, j)] == length[w]-1:
        yield s, append(append(w, j), t), j


def main():
    words = reduced_words()
    length = {w: len(word) for w, word in words.items()}
    print("Coxeter order:", len(words), "maximum length:", max(length.values()))
    # Start with mixed annihilation on the four-edge. At a distant
    # pair (s,t), insert the odd triple-cup identity at s or at t.
    zero = {(1,2)}
    for _ in range(2):
        zero |= {(s,t) for s in LEFT for t in RIGHT
                 if abs(s-t)>1 and ((1-s,t) in zero or (s,5-t) in zero)}
    assert zero == {(s,t) for s in LEFT for t in RIGHT}
    print("Length-zero endpoint pairs excluded by propagation:", len(zero))
    survivors = set()
    for s in LEFT:
        for t in RIGHT:
            retained = [w for w in words if length[w] and not shortened(s,w,t,length)]
            survivors.update((s,w,t) for w in retained)
            print(f"({s},{t}) after strict reductions:", [words[w] for w in retained])
    assert {(s, words[w], t) for s, w, t in survivors} == {
        (0, "1", 2), (0, "1213", 2), (0, "12103210213", 2),
        (0, "12", 3), (0, "12103212", 3), (1, "0213", 2),
        (1, "2", 3), (1, "0212", 3), (1, "02123210212", 3),
    }
    counts = [len(survivors)]
    while survivors:
        revised = {triple for triple in survivors
                   if all(other in survivors for other in implications(*triple, length))}
        if revised == survivors:
            raise AssertionError(sorted((s,words[w],t) for s,w,t in survivors))
        survivors = revised
        counts.append(len(survivors))
    assert counts == [9, 1, 0]
    print("Survivors under odd-edge implications:", counts)
    print("PASS: the two color ideals annihilate one another by word reversal.")


if __name__ == "__main__":
    main()

