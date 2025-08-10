from tukey_morphisms.set_cover import greedy_set_cover

def test_greedy_set_cover_basic():
    sets = {
        0: {0,1},
        1: {1,2},
        2: {2,3}
    }
    universe = {0,1,2,3}
    chosen = greedy_set_cover(sets, universe)
    # chosen must be a list and cover the universe
    covered = set().union(*[sets[i] for i in chosen])
    assert covered == universe
    assert isinstance(chosen, list)
