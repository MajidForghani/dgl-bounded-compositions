"""Mutable-vector enumerators for bounded compositions.

Inputs are a sequence of nonnegative integers and a nonnegative integer target.
Each visit borrows the same list. Do not mutate it, and copy it if retaining it.
Optional change(index, delta) calls use original zero-based coordinate indices.
FB and Q can perform internal cleanup after the last visit on exhaustion.
"""


def workspace(bounds):
    vector = [0] * len(bounds)
    active = [i for i, bound in enumerate(bounds) if bound > 0]
    if len(active) == len(bounds):
        return vector, vector, bounds, None
    return vector, [0] * len(active), [bounds[i] for i in active], active


def writer(vector, digits, active, change):
    """Give all methods the same storage and change notification interface."""
    def put(i, value):
        old = digits[i]
        digits[i] = value
        if active is not None:
            i = active[i]
            vector[i] = value
        if change is not None and old != value:
            change(i, value - old)

    return put


def dgl(bounds, demand, change=None):
    vector, y, m, active = workspace(bounds)
    if demand == 0:
        yield vector
        return

    k = len(m)
    suffix = [0] * (k + 1)
    for i in range(k - 1, -1, -1):
        suffix[i] = m[i] + suffix[i + 1]
    if demand > suffix[0]:
        return
    put = writer(vector, y, active, change)
    end = k - 1

    # Initial right-packed composition.
    r = b = end
    remainder = demand
    while remainder > m[b]:
        put(b, m[b])
        remainder -= m[b]
        b -= 1
    put(b, remainder)
    u = min(end - 1, b if y[b] < m[b] else b - 1)
    yield vector
    if k == 1:
        return

    while True:
        if r == end and y[end] == m[end]:
            # Start a one-unit deficit, then move it right.
            while u >= 0 and y[u] == m[u]:
                u -= 1
            if u < 0:
                return
            put(u, y[u] + 1)
            put(u + 1, m[u + 1] - 1)
            yield vector
            for q in range(u + 1, end):
                put(q, m[q])
                put(q + 1, m[q + 1] - 1)
                yield vector
            if y[u] == m[u]:
                u -= 1
            if m[end] == 1:
                r = end - 1
                u = min(u, end - 2)
            continue

        if r == end and u == end - 1 and y[u] < m[u]:
            transfers = min(m[u] - y[u], y[end])
            for _ in range(transfers):
                put(u, y[u] + 1)
                put(end, y[end] - 1)
                yield vector
            if y[end] == 0:
                r = end - 1
            u = end - 2
            continue

        if r < end and y[r] == 1 and r > 0 and y[r - 1] < m[r - 1]:
            # A single unit can move across zero coordinates.
            while r > 0 and y[r - 1] == 0:
                put(r, 0)
                put(r - 1, 1)
                r -= 1
                yield vector
            if r > 0 and y[r - 1] < m[r - 1]:
                put(r, 0)
                put(r - 1, y[r - 1] + 1)
                r -= 1
                yield vector
            u = r - 1
            continue

        p = u
        while p >= 0 and y[p] == m[p]:
            p -= 1
        if p < 0:
            return
        old_right = y[r]
        remainder = suffix[p + 1] - suffix[r] + old_right - 1
        put(p, y[p] + 1)

        if remainder <= suffix[r + 1]:
            # The old and new positive parts of the suffix are disjoint.
            for q in range(p + 1, r + 1):
                put(q, 0)
            b = end
            while remainder > m[b]:
                put(b, m[b])
                remainder -= m[b]
                b -= 1
            put(b, remainder)
            u = min(end - 1, b if y[b] < m[b] else b - 1)
        else:
            for q in range(r + 1, k):
                put(q, m[q])
            at_r = remainder - suffix[r + 1]
            if at_r <= m[r]:
                if at_r != old_right:
                    put(r, at_r)
                for q in range(p + 1, r):
                    put(q, 0)
                u = min(end - 1, r if at_r < m[r] else r - 1)
            else:
                if old_right < m[r]:
                    put(r, m[r])
                slack = suffix[r] - old_right + 1
                b = p + 1
                while slack >= m[b]:
                    put(b, 0)
                    slack -= m[b]
                    b += 1
                if slack:
                    put(b, m[b] - slack)
                    u = b
                else:
                    u = b - 1
        r = end
        yield vector


def fb2015(bounds, demand, change=None):
    """Algorithm 1 of Forghani-elahabad and Bonani, with streamed visits."""
    vector, y, m, active = workspace(bounds)
    if demand > sum(m):
        return
    if demand == 0:
        yield vector
        return
    put = writer(vector, y, active, change)
    end = len(m) - 1
    remainder = demand

    while True:
        i = end
        while remainder:
            amount = min(remainder, m[i])
            put(i, amount)
            remainder -= amount
            i -= 1
        yield vector
        i = end
        while i > 0:
            remainder += y[i]
            put(i, 0)
            i -= 1
            if y[i] < m[i] and remainder:
                put(i, y[i] + 1)
                remainder -= 1
                break
        else:
            return


def knuth_q(bounds, demand, change=None):
    """Knuth's bounded-composition Algorithm Q with indices reversed."""
    vector, y, m, active = workspace(bounds)
    if demand > sum(m):
        return
    if demand == 0:
        yield vector
        return
    put = writer(vector, y, active, change)
    end = len(m) - 1
    remainder = demand

    while True:
        j = end
        while remainder > m[j]:
            put(j, m[j])
            remainder -= m[j]
            j -= 1
        put(j, remainder)
        while True:
            yield vector
            if j < end and y[end] > 0:
                # Q7. Track the current deficit as it moves right.
                while j >= 0 and y[j] == m[j]:
                    j -= 1
                if j < 0:
                    return
                put(j, y[j] + 1)
                j += 1
                put(j, y[j] - 1)
                if j == end and y[end] == 0:
                    j = end - 1
                continue

            # Q4-Q6. Gather the residual, clearing full entries passed.
            if j == end:
                remainder = y[end] - 1
                j = end - 1
            else:
                remainder = y[j] - 1
                put(j, 0)
                j -= 1
            while j >= 0 and y[j] == m[j]:
                remainder += m[j]
                put(j, 0)
                j -= 1
            if j < 0:
                return
            put(j, y[j] + 1)
            if remainder == 0:
                put(end, 0)
                continue
            break


METHODS = {"dgl": dgl, "q": knuth_q, "fb2015": fb2015}
