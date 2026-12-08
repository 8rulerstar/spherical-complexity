"""Attach the proved overlap status to each directed entropy-loss row."""
import csv
from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path

P = Path(__file__).absolute().parent
# These rational endpoints lie on opposite sides of the .01 contact.
# independent-check/contact and independent-check/overlap certify the two sides.
CONTACT_LEFT = D('.74517516427582')
CONTACT_RIGHT = D('.74517516427588')
FIXED_Q = '.78866946587'


def read(name):
    with (P / name).open() as f:
        return list(csv.DictReader(f))


def check_contact_inputs():
    """Check the domains of the recorded certificates used in the classification."""
    exterior = read('../independent-check/overlap/exterior.csv')
    assert len(exterior) == 4395 and all(F(r['epsilon']) == F('.01') for r in exterior)
    assert min(F(r['e_lo']) for r in exterior) == F('.6721329758')
    assert max(F(r['e_hi']) for r in exterior) == F('.74517518')
    for name in ('boxes.csv', 'replay-boxes.csv'):
        boxes = read('../independent-check/contact/' + name)
        local = [r for r in boxes if F(r['q_lo']) < F(r['q_hi'])]
        ray = [r for r in boxes if F(r['q_lo']) == F(r['q_hi'])]
        assert all(F(r['e_lo']) == F('.74517515') and F(r['e_hi']) == F('.74517518') for r in local)
        assert F(local[0]['q_lo']) == F('.786') and F(local[-1]['q_hi']) == F('.791')
        assert all(F(a['q_hi']) == F(b['q_lo']) for a,b in zip(local,local[1:]))
        assert F(ray[0]['e_lo']) == F('.74517518') and F(ray[-1]['e_hi']) == F('.75')
        assert all(F(a['e_hi']) == F(b['e_lo']) for a,b in zip(ray,ray[1:]))
        assert all(F(r['q_lo']) == F(FIXED_Q) for r in ray)
        assert F('.786') < F(FIXED_Q) < F('.791')
        assert all(D(r['d_e_lower_display']) > 0 for r in boxes)
    assert D('.74517515') < CONTACT_LEFT < CONTACT_RIGHT < D('.74517518')


def main():
    if not __debug__:
        raise ValueError('Enable assertions.')
    check_contact_inputs()
    rows = read('loss/loss.csv')
    slabs = read('cover/slabs.csv')
    fail = read('cover/controls.csv')
    replies = {(D(x['e']), D(x['epsilon'])): x for x in fail if x['required_sign'] == '1'}
    out = []
    entries = {}
    for r in rows:
        e, k = D(r['e']), D(r['epsilon'])
        direct = any(D(s['epsilon']) == k and D(s['e_left']) <= e <= D(s['e_right']) for s in slabs)
        earlier = k == D('.03') and e in set(map(D, ['.69', '.70', '.72', '.74']))
        small = D('.70') <= e and k <= min(D('1e-9'), (D('.74564467728126') - e)/2)
        negative_side = k == D('.01') and D('.6721329758') <= e <= CONTACT_LEFT
        fixed_positive = k == D('.01') and CONTACT_RIGHT <= e <= D('.75')
        point = replies.get((e, k))
        if point:
            assert D(point['primary_lo']) > 0 and D(point['replay_lo']) > 0
        assert not ((negative_side or direct or earlier or small) and (fixed_positive or point))
        q = ''
        if negative_side:
            tag, reason = 'all_nonzero_overlaps_negative', 'contact_and_exterior_negative'
        elif direct or earlier or small:
            tag = 'all_nonzero_overlaps_negative'
            reason = 'finite_slack_rectangle' if direct else 'earlier_fixed_energy' if earlier else 'uniform_slack_rule'
        elif fixed_positive:
            # The same certified q works on the entire upper branch, including .75.
            tag, reason, q = 'positive_at_witness', 'fixed_overlap_contact_continuation', FIXED_Q
        elif point:
            tag, reason, q = 'positive_at_witness', 'interval_saddle', point['q']
        else:
            tag, reason = 'one_state_and_curvature_only', 'no_global_claim_in_table'
        entries[(e,k)] = tag
        out.append(dict(r, overlap_status=tag, reason=reason, counterexample_q=q))
    assert len(entries) == len(out) == 110 and len(replies) == 4 and len(slabs) == 5
    assert all(entries[D('.70'),D(x)] == 'all_nonzero_overlaps_negative' for x in ['.01','.001','.0001'])
    assert entries[D('.69'), D('.01')] == 'all_nonzero_overlaps_negative'
    assert entries[D('.75'), D('.01')] == 'positive_at_witness'
    assert entries[D('.74564467728'),D('1e-13')] == 'all_nonzero_overlaps_negative'
    assert entries[D('.74564'),D('.001')] == 'positive_at_witness'
    statuses = Counter(entries.values())
    assert statuses == {'all_nonzero_overlaps_negative':49, 'positive_at_witness':9, 'one_state_and_curvature_only':52}
    with (P/'comparison.csv').open('w') as f:
        w = csv.DictWriter(f,fieldnames=out[0].keys())
        w.writeheader()
        w.writerows(out)
    print(dict(statuses))


if __name__ == '__main__':
    main()
