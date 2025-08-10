from typing import Dict, Set, Iterable, Tuple, List

def greedy_set_cover(sets: Dict[int, Set[int]], universe: Set[int]) -> List[int]:
    """
    Greedy set cover: return list of chosen set-ids.
    sets: mapping id -> set(elements)
    universe: set of elements to cover
    """
    covered = set()
    chosen = []
    remaining = set(sets.keys())
    while covered != universe and remaining:
        # pick set which covers the largest number of uncovered elements
        best = max(remaining, key=lambda s: len(sets[s] - covered))
        chosen.append(best)
        covered |= sets[best]
        remaining.remove(best)
    return chosen
