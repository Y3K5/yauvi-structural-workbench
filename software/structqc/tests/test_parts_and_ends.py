"""Fused partners, tied places, chain ends and damaged sequence links.

Every sequence here is made up. The PDB entries are named because they showed the fault first."""
import random
import unittest

import pytest

from structqc import core
from structqc.core import analyze
from test_structqc import _gapped, _with_notes


class PlacesByRule(unittest.TestCase):
    """The rules on letters alone: what a file says about its parts, and where each residue may stand."""
    qc = core
    FAR = 'KWWIWWEWWEWWGWWKWWLWWVWWWWWWWW'      # thirty letters that hold a tag's letters far apart
    own = 'KIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQVAATGDGPDIIFWAHDRFGGYAQSGLLAEITPDKAFQDKLYPFTWDAVRYNGKLIAYPIAVEALSLIYNKDLLPNPPKTWEEIPALDKELKAKGKSALMFNLQEPYFTWPLI'

    def test_the_whole_sequence_of_a_file_is_marked_too(self):
        """The whole declared sequence is placed, also residues without coordinates. With and without another reason in the file."""
        reference = self.FAR + self.own[8:]; size = len(self.own); bad = dict(notes={}, parts=[], unread=True)
        for name, letters, told, extra in (('no reason', self.own, bad, 0), ('a partner behind it', self.own + 'WYHWCWYHCWWHYCWHWYCHW' * 2, dict(notes={}, parts=[('UniProt P2', size + 1, size + 42)], unread=True), 42)):
            with self.subTest(name):
                places, open_, why = self.qc.place_polymer(letters, reference, told); early = {i for i in range(8) if i in places}
                self.assertTrue(early); self.assertEqual({i for i, o in open_.items() if None in o}, early); self.assertEqual(len(why), extra)

    def test_a_link_that_names_no_protein_counts_as_unreadable_for_every_protein(self):
        table = {'_struct_ref_seq.align_id': ['1'], '_struct_ref_seq.ref_id': ['9'], '_struct_ref_seq.seq_align_beg': ['1'], '_struct_ref_seq.seq_align_end': ['50'], '_entity_poly.entity_id': ['1', '2']}
        self.assertEqual(self.qc._file_notes(lambda n: table.get(n, [])), {e: dict(notes={}, parts=[], unread=True) for e in '12'})
        self.assertEqual(self.qc._file_notes(lambda n: {'_entity_poly.entity_id': ['1', '2']}.get(n, [])), {})

    def made(self, n, seed):
        import random
        r = random.Random(seed); return ''.join(r.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(n))

    def test_a_fused_partner_scattered_over_a_long_reference_gets_no_place(self):
        """6HKA has 33 residues of a protein of 3,056 and 54 of another one, whose letters fit when scattered."""
        for seed in range(12):
            nat, partner = self.made(2500, seed), self.made(54, f'p{seed}'); own = nat[2400:2433]
            told = dict(notes={55: 'linker', 56: 'linker'}, parts=[('UniProt P1', 1, 54), ('UniProt P2', 57, 89)])
            with self.subTest(seed):
                p, u, w = self.qc.place_polymer(partner + 'GS' + own, nat, told)
                self.assertEqual(p, {56 + k: 2401 + k for k in range(33)}); self.assertEqual(w[0], 'part of another protein, UniProt P1')
        # another entry for a stretch the reference does contain: it keeps its place, also a short one
        nat = self.made(300, 'same')
        for cut in (3, 6, 60):
            p, u, w = self.qc.place_polymer(nat, nat + 'AG', dict(notes={}, parts=[('UniProt P1', 1, cut), ('UniProt P2', cut + 1, 300)]))
            self.assertEqual((p, u, w), ({i: i + 1 for i in range(300)}, {}, {}))
        # a short partner that finds its letters apart from each other
        nat = 'MA' + self.made(400, 'short'); p, u, w = self.qc.place_polymer('WHWCH' + 'GG' + nat[200:260], nat, dict(notes={6: 'linker', 7: 'linker'}, parts=[('UniProt P1', 1, 5), ('UniProt P2', 8, 67)]))
        self.assertEqual(sorted(p), list(range(7, 67)))

    def test_a_linked_part_seen_in_pieces_is_judged_piece_by_piece(self):
        """A made-up chain lost 16 right places when its three pieces were judged as one line."""
        nat = self.made(200, 'pieces'); seen = [*range(20, 33), *range(60, 70), *range(120, 160)]
        letters = ''.join(nat[i] if n not in (3, 9, 16) else 'W' for n, i in enumerate(seen)); told = dict(notes={}, parts=[('UniProt P1', 1, 100)]); joined = [b == a + 1 for a, b in zip(seen, seen[1:])] + [False]
        p, s, u, w = self.qc._place(letters, nat, [None] * len(seen), None, joined, told, [(i + 1, '') for i in seen])
        self.assertEqual(w, {}); self.assertEqual([p[k] for k in range(len(seen))], [i + 1 for i in seen])
        # pieces all too short to judge: the older rule decides, and nothing is taken away
        seen = [*range(20, 27), *range(40, 47), *range(120, 160)]; letters = ''.join(nat[i] for i in seen); joined = [b == a + 1 for a, b in zip(seen, seen[1:])] + [False]
        self.assertEqual(self.qc._place(letters, nat, [None] * len(seen), None, joined, told, [(i + 1, '') for i in seen])[3], {})

    def test_two_equally_good_places_are_both_shown(self):
        """Residues 622 and 623 of 9S9T differ from the reference, so the gap beside them fits before or after them."""
        nat = self.made(60, 'left') + 'DKTLMRE' + self.made(60, 'right')
        for changed in ('W', 'WY', 'WYW'):
            own = nat[:60] + changed + nat[62 + len(changed) - 0:]                    # two residues of the reference are gone
            p, u, _ = self.qc.place_polymer(own, nat)
            for k in range(len(changed)):
                with self.subTest(changed, k=k):
                    self.assertLessEqual({61 + k, 63 + k}, {p[60 + k], *u[60 + k]})
            self.assertEqual({i for i in u if not 59 < i < 60 + len(changed)}, set()); self.assertEqual(p[len(own) - 1], len(nat))
        # the other way round: residues too many, none of them like the reference, at the end of the chain
        nat = self.made(80, 'tail') + 'DEDE'; p, u, _ = self.qc.place_polymer(nat[:80] + 'WWWWWWW', nat)
        self.assertEqual([p.get(i) for i in range(80)], list(range(1, 81)))
        for i in range(80, 87):
            self.assertTrue(p.get(i) is None or None in u[i], (i, p.get(i), u.get(i)))

    def test_changed_residues_that_match_a_letter_inside_the_gap(self):
        nat = self.made(60, 'l') + 'AAKHAAAAAAAAAAAAAAAA' + self.made(60, 'r'); own = nat[:60] + 'MKHF' + nat[84:]
        p, u, _ = self.qc.place_polymer(own, nat)
        for k in range(4):
            self.assertLessEqual({61 + k, 81 + k}, {p[60 + k], *u[60 + k]})
        self.assertEqual(set(u), {60, 61, 62, 63})
        # an island whose right-hand place has a letter of its own: both neighbors' places are offered
        nat = 'ACDEFGHIKL' + 'NNWNNNNNNY' + 'QRSTVYACDE'; own = 'ACDEFGHIKL' + 'WNY' + 'QRSTVYACDE'
        at = {**{i: i + 1 for i in range(10)}, 10: 13, 11: 14, 12: 15, **{i: i + 8 for i in range(13, 23)}}
        found = self.qc._islands(at, own, nat); self.assertEqual([found[10][:2], found[11][:2], found[12][:2]], [[11, 18], [12, 19], [13, 20]])
        self.assertEqual(self.qc._islands(at, own, nat, [i != 11 for i in range(23)]), {})                    # not one unbroken stretch
        # beside an island the gap can also stand further on: residue 13 differs from both of its places
        own = 'ACDEFGHIKL' + 'WNY' + 'WRSTVYACDE'; self.assertIn(14, self.qc._islands(at, own, nat)[13])

    def test_a_gap_moves_both_ways_and_past_a_better_letter(self):
        gaps = self.qc._even_gaps
        nat = 'ACDEFGHIKL' + 'MMMM' + 'QRSTVYACDE'; own = 'ACDEFGHIWW' + 'QRSTVYACDE'
        before = {**{i: i + 1 for i in range(10)}, **{i: i + 5 for i in range(10, 20)}}; after = {**{i: i + 1 for i in range(8)}, **{i: i + 5 for i in range(8, 20)}}
        self.assertEqual(gaps(before, own, nat), {9: [14], 8: [13]}); self.assertEqual(gaps(after, own, nat), {8: [9], 9: [10]})
        nat = 'ACDEFGHI' + 'MWMM' + 'WLQRSTVYACDE'; own = 'ACDEFGHI' + 'WW' + 'QRSTVYACDE'                       # the first letter fits only here, the second only there
        at = {**{i: i + 1 for i in range(8)}, **{i: i + 5 for i in range(8, 20)}}; self.assertEqual(gaps(at, own, nat), {8: [9], 9: [10]})
        own = 'ACDEFGHI' + '**' + 'WRSTVYACDE'; nat = 'ACDEFGHI' + 'QRSTVYACDE'                                 # hidden letters are added residues, not a gap that can move
        self.assertEqual(gaps({**{i: i + 1 for i in range(8)}, **{i: i - 1 for i in range(10, 20)}}, own, nat), {})

    def test_a_leftover_beyond_an_added_residue(self):
        """9FZA starts G-P-R, the protein ...Q-G-R; P is an insertion. 1NW4 starts M-A-L-D, the protein M-D."""
        nat = self.made(30, 'n') + 'QG' + 'R' + self.made(60, 'c')
        p, u, w = self.qc.place_polymer('GP' + nat[32:], nat, dict(notes={2: 'insertion'}, parts=[('UniProt P1', 1, 63)]))
        self.assertEqual((p[0], u[0], w), (32, [None], {1: 'insertion'})); self.assertEqual(p[2], 33)
        nat = 'MD' + self.made(80, 'nw'); p, u, w = self.qc.place_polymer('MAL' + nat[1:], nat, dict(notes={2: 'cloning artifact', 3: 'cloning artifact'}, parts=[('UniProt P1', 1, len(nat) + 2)]))
        self.assertEqual((p[0], u), (1, {0: [None]})); self.assertEqual(p[3], 2)
        p, u, w = self.qc.place_polymer(nat[1:] + 'GSW', nat, dict(notes={len(nat): 'expression tag', len(nat) + 1: 'expression tag'}, parts=[('UniProt P1', 1, len(nat) + 2)]))
        own = 'MAL' + nat[1:]; p, s, u, w = self.qc._place(own, nat, [None] * len(own), None, [True] * (len(own) - 1) + [False], dict(notes={(2, ''): 'cloning artifact', (3, ''): 'cloning artifact'}, parts=[('UniProt P1', 1, len(own))]), [(i + 1, '') for i in range(len(own))])
        self.assertEqual((p[0], u), (1, {0: [None]}))                                 # the same without position labels
        p, u, w = self.qc.place_polymer(nat[1:] + 'GSW', nat, dict(notes={len(nat): 'expression tag', len(nat) + 1: 'expression tag'}, parts=[('UniProt P1', 1, len(nat) + 2)]))
        self.assertNotIn(len(nat) + 1, p)                                             # no room beside the protein: no place

    def test_a_moved_end_residue_keeps_a_place_that_fits(self):
        """Moving one to three end residues beside the protein must not drop an earlier place whose letter fits."""
        nat = 'MKT' + self.made(120, 'mk'); tag = 'GSHHHHH'
        for own, shown, offered in (('MW' + tag + nat[3:], 2, [1, None]), ('MW' + tag + nat[1:], 1, [None])):
            with self.subTest(own[:2] + str(shown)):
                k = own.index(tag); p, u, w = self.qc.place_polymer(own, nat, dict(notes={i + 1: 'expression tag' for i in range(k, k + 7)}, parts=[('UniProt P1', 1, k), ('UniProt P1', k + 8, len(own))]))
                self.assertEqual((p.get(0), u.get(0)), (shown, offered))             # M fits position 1: shown there, or offered beside the protein

    def test_a_modified_end_residue_outside_the_link(self):
        """1BAH starts with pyroglutamic acid (PCA), made from the glutamine of the protein; the link starts one residue later."""
        nat = 'SEAQ' + self.made(60, 'pca'); own = 'X' + nat[4:]; told = lambda **more: dict(notes={}, parts=[('UniProt P1', 2, 61)], **more)
        p, u, w = self.qc.place_polymer(own, nat, told(parents={1: 'QE'})); self.assertEqual((p[0], u[0], w), (4, [None], {}))
        for other in ({}, {'parents': {1: 'K'}}):                                      # an end cap has no letter, another residue has the wrong one
            p, u, w = self.qc.place_polymer(own, nat, told(**other)); self.assertNotIn(0, p); self.assertEqual(w, {0: 'not linked to a sequence database'})

    def test_a_lost_table_of_links_is_noticed_and_its_notes_still_count(self):
        note = {'_struct_ref_seq_dif.align_id': ['1', '1', '2'], '_struct_ref_seq_dif.seq_num': ['1', '2', '1'], '_struct_ref_seq_dif.details': ["'expression tag'", "'expression tag'", "'engineered mutation'"]}
        poly = {'_entity_poly.entity_id': ['1', '2'], '_entity_poly.pdbx_strand_id': ['A,C', 'B']}
        read = lambda *t: self.qc._file_notes(lambda n: {k: v for x in t for k, v in x.items()}.get(n, []))
        tag, empty = dict(notes={1: 'expression tag', 2: 'expression tag'}, parts=[], unread=True), dict(notes={}, parts=[], unread=True)
        self.assertEqual(read(note, poly, {'_struct_ref_seq_dif.pdbx_pdb_strand_id': ['C', 'C', 'B']}), {'1': tag, '2': empty})
        self.assertEqual(read(note, poly), {'1': empty, '2': empty})                       # nothing says which protein the notes belong to
        ref = {'_struct_ref.id': ['1', '2'], '_struct_ref.db_name': ['UNP', 'UNP'], '_struct_ref.pdbx_db_accession': ['P1', 'P2'], '_struct_ref.entity_id': ['1', '2']}
        link = lambda *n: {'_struct_ref_seq.align_id': [*n], '_struct_ref_seq.ref_id': [*n], '_struct_ref_seq.seq_align_beg': ['3'] * len(n), '_struct_ref_seq.seq_align_end': ['50'] * len(n)}
        self.assertEqual(read(ref, poly), {'1': empty, '2': empty}); self.assertEqual(read(ref, poly, link('1')), {'1': dict(notes={}, parts=[('UniProt P1', 3, 50)]), '2': empty})
        whole = read(ref, poly, link('1', '2'), note, {'_struct_ref_seq_dif.pdbx_pdb_strand_id': ['C', 'C', 'B']})
        self.assertEqual(whole['1'], dict(notes=tag['notes'], parts=[('UniProt P1', 3, 50)])); self.assertNotIn('unread', whole['2'])

    def test_a_differing_end_and_a_piece_behind_a_gap_are_not_sure(self):
        mark = lambda letters, places, joined=None: (lambda u: (self.qc._mark_unlinked(places, u, letters, self.own, set(range(len(letters))), joined), u)[1])({})
        n = 30; at = {i: i + 1 for i in range(n)}
        self.assertEqual(mark(self.own[:n], at), {}); self.assertEqual(mark('W' + self.own[1:n], at), {0: [None]})
        self.assertEqual(mark(self.own[0] + 'WWW' + self.own[4:n], at), {i: [None] for i in range(4)})          # one equal letter behind three differing ones
        cut = [i != 4 for i in range(n)]; self.assertEqual(mark(self.own[:n], at, cut), {i: [None] for i in range(5)})
        kept = {2: [77]}; self.qc._mark_unlinked(at, kept, self.own[:n], self.own, set(range(5)), cut); self.assertEqual(kept[2], [77, None])


# --- the same on whole files ---

def _with_links(path, *links, notes=''):
    """The made-up file with a table of links: (first residue, last residue, accession)."""
    path.write_text(path.read_text() + '#\nloop_\n_struct_ref.id\n_struct_ref.db_name\n_struct_ref.pdbx_db_accession\n_struct_ref.entity_id\n'
                    + ''.join(f'{n} UNP {name} 1\n' for n, (_, _, name) in enumerate(links, 1))
                    + '#\nloop_\n_struct_ref_seq.align_id\n_struct_ref_seq.ref_id\n_struct_ref_seq.seq_align_beg\n_struct_ref_seq.seq_align_end\n'
                    + ''.join(f'{n} {n} {a} {b}\n' for n, (a, b, _) in enumerate(links, 1)) + '#\n')


def test_a_partner_scattered_over_a_long_reference_gets_no_place_in_the_result(tmp_path):
    path, seq = _gapped(tmp_path, missing=[]); _with_links(path, (1, 17, 'P2'), (18, 34, 'P1'))
    r = random.Random(3); reference = ''.join(r.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(2500)) + seq[17:]
    found = analyze(path, reference_sequence=reference, chain='A')
    assert [x['sequence_index'] for x in found['residues']] == [None] * 17 + list(range(2501, 2518))
    assert {x['no_position_reason'] for x in found['residues'][:17]} == {'part of another protein, UniProt P2'}


@pytest.mark.parametrize('first, last, words', [('?', 34, 'is missing or cannot be read'), (20, 34, 'links only a part of this protein')])
def test_damaged_links_are_said_and_doubtful_residues_marked(tmp_path, first, last, words):
    path, seq = _gapped(tmp_path, missing=[]); _with_links(path, (first, last, 'P1'))
    reference = ''.join(c + 'WWW' for c in seq[:6]) + seq[6:]                    # the first six letters stand far apart
    found = analyze(path, reference_sequence=reference, chain='A'); rows = found['residues']
    assert any(words in w and 'or none' in w for w in found['warnings'])
    assert [x['sequence_index'] for x in rows[6:]] == list(range(25, 53))
    placed = [x for x in rows[:6] if x['sequence_index']]; assert placed and all(None in x['sequence_index_alternatives'] for x in placed)


def test_complete_links_give_no_warning(tmp_path):
    path, seq = _gapped(tmp_path, missing=[]); _with_links(path, (1, 34, 'P1'))
    found = analyze(path, reference_sequence=seq, chain='A')
    assert not [w for w in found['warnings'] if 'letters alone' in w] and 'sequence_links' not in found['completeness']


@pytest.mark.parametrize('name, parents', [('PCA', {1: 'QE'}), ('CSO', {1: 'C'}), ('ACE', None), ('MSE', None)])
def test_the_parent_letter_of_a_changed_residue_is_read(tmp_path, name, parents):
    path, _ = _gapped(tmp_path, missing=[]); _with_links(path, (2, 34, 'P1'))
    text = path.read_text(); assert text.count('\n1 1 MET\n') == 1; path.write_text(text.replace('\n1 1 MET\n', f'\n1 1 {name}\n').replace(' MET A 1 1 ', f' {name} A 1 1 '))
    assert core._gemmi_metadata(path)['notes']['1'].get('parents') == parents
