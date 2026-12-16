"""Find a balanced set of recipient squares for a proposed patch."""
import numpy as np


def neighbors(x, y, threshold):
    """One list per donor, in descending order of separating-axis penetration."""
    u = y[:, None, 0] - x[None, :, 0]
    v = y[:, None, 1] - x[None, :, 1]
    c, s = np.cos(y[:, None, 2]), np.sin(y[:, None, 2])
    d, t = np.cos(x[None, :, 2]), np.sin(x[None, :, 2])
    radius = .5 * (1 + abs(c*d + s*t) + abs(s*d - c*t))
    projection = np.maximum.reduce([
        abs(c*u + s*v), abs(c*v - s*u), abs(d*u + t*v), abs(d*v - t*u)
    ])
    depth = radius - projection
    return [
        [int(i) for i in np.argsort(-row) if row[i] > threshold]
        for row in depth
    ]


def closure(x, y, threshold=.09, first=0):
    """Compute a maximum matching, then explore alternating edges from first."""
    graph = neighbors(x, y, threshold)
    match = {}

    def augment(j, seen):
        if j in seen:
            return False
        seen.add(j)
        for i in graph[j]:
            if i not in match:
                match[i] = j
                return True
        for i in graph[j]:
            if augment(match[i], seen):
                match[i] = j
                return True
        return False

    for j in range(len(y)):
        augment(j, set())

    # The donor list doubles as a breadth-first queue.
    donor, recipient = [first], []
    for j in donor:
        for i in graph[j]:
            if i not in recipient:
                recipient.append(i)
                if i in match and match[i] not in donor:
                    donor.append(match[i])
    return donor, recipient
