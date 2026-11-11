"""Set operations that preserve uncertain participation evidence."""


def lost_participants(native_inner, native_outer, restricted_inner, restricted_outer):
    ni, no, ri, ro = map(set, [native_inner, native_outer, restricted_inner, restricted_outer])
    if not ni <= no or not ri <= ro:
        raise ValueError('Invalid input participation bounds')
    return {'inner': sorted(ni - ro), 'outer': sorted(no - ri)}
