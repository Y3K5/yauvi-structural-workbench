"""Chain ends that stand away, tags without a label, and links to another form of the sequence.

Sequences are made up unless a test names a PDB entry; those entries showed the fault first."""
import unittest

from structqc import core
from structqc.core import analyze
from test_parts_and_ends import _with_links
from test_structqc import _gapped


class EndsOfAChain(unittest.TestCase):
    """A short end placed far away by a few chance letters, and a tag shown as part of the protein."""

    @classmethod
    def setUpClass(cls):
        import random
        cls.qc = core; r = random.Random(58); cls.nat = 'M' + ''.join(r.choice('ADEFIKLNPQRTVY') for _ in range(599))      # no G, S, H, C, W, one M
        cls.itself = dict(notes={}, parts=[('PDB 1XYZ', 1, 999)]); cls.linked = dict(notes={}, parts=[('UniProt P1', 1, 999)])

    def place(self, letters, nat, told):
        return self.qc.place_polymer(letters, nat, told)

    def body(self, places, open_, first, count, start):
        self.assertEqual([places.get(i) for i in range(first, first + count)], list(range(start, start + count))); self.assertFalse(set(range(first, first + count)) & set(open_))

    def test_a_first_residue_is_shown_beside_the_rest_like_4gat(self):
        for told, other in ((self.linked, [1]), (self.itself, [1, None]), (None, [1, None])):
            p, u, w = self.place('M' + self.nat[300:380], self.nat, told); self.assertEqual((p[0], u[0], w), (300, other, {})); self.body(p, u, 1, 80, 301)

    def test_a_last_residue_is_shown_beside_the_rest(self):
        nat = self.nat + 'W'; p, u, _ = self.place(self.nat[100:180] + 'W', nat, self.linked); self.assertEqual((p[80], u[80]), (181, [601])); self.body(p, u, 0, 80, 101)

    def test_a_short_piece_after_a_noted_tag_like_3mae(self):
        nat = self.nat[:4] + 'WSTMP' + self.nat[9:]; told = dict(notes={1: 'expression tag', 2: 'expression tag', 3: 'expression tag'}, parts=[('UniProt P1', 4, 88)])
        p, u, w = self.place('GSH' + 'WCCMP' + nat[300:380], nat, told); self.assertEqual(sorted(w), [0, 1, 2]); self.body(p, u, 8, 80, 301)
        self.assertEqual([p[i] for i in range(3, 8)], [296, 297, 298, 299, 300]); self.assertTrue(all(5 + i - 3 in u[i] for i in range(3, 8)))

    def test_an_unlinked_tag_is_never_certain_like_6bux_and_4mby(self):
        far = self.nat[:40] + 'GP' + self.nat[42:130] + 'LGA' + self.nat[133:]                  # letters of the tag, by chance
        blocks = self.nat[:40] + 'GSHCWWCWGWW' + self.nat[51:]                                  # a longer tag half agrees far away
        for tag in ('GSHM', 'GPLGS', 'GSHCASCTCCHCCGHGS', 'MGSSHHHHHHSSGLVPRGSH'):
            for nat in (self.nat, far, blocks):
                for told in (self.itself, None):
                    with self.subTest(tag=tag, told=bool(told)):
                        p, u, _ = self.place(tag + nat[300:420], nat, told); self.body(p, u, len(tag), 120, 301)
                        self.assertTrue(all(None in u.get(i, []) for i in range(len(tag)) if i in p), (p.get(0), u))
                        p, u, _ = self.place(nat[300:420] + tag, nat, told); self.body(p, u, 0, 119, 301); self.assertEqual(p[119], 420); self.assertNotIn(None, u.get(119, []))
                        self.assertTrue(all(None in u.get(i, []) for i in range(120, 120 + len(tag)) if i in p), u)

    def test_a_residue_too_many_beside_the_rest_like_3mae(self):
        nat = self.nat[:4] + 'KITMP' + self.nat[9:292] + 'DKEATPNP' + self.nat[300:]; told = dict(notes={1: 'expression tag', 2: 'expression tag', 3: 'expression tag'}, parts=[('UniProt P1', 4, 91)])
        p, u, _ = self.place('GSH' + 'KAAMPTPP' + nat[300:380], nat, told); self.body(p, u, 11, 80, 301); self.assertEqual([p.get(i) for i in range(3, 9)], list(range(294, 300)))
        self.assertEqual(sum(i in p for i in (9, 10)), 1); self.assertTrue(9 in u and 10 in u)          # either P can be the one too many

    CORE = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV'

    def test_an_offered_place_is_never_dropped(self):
        for x in 'WX':
            p, u, _ = self.place(self.CORE + x + 'FG', self.CORE + 'CDEFG', self.linked); self.assertEqual({p[40], *u[40]}, {41, 43})

    def test_a_right_residue_is_not_skipped_for_a_slightly_better_fit(self):
        p, u, _ = self.place('VPRVGGPEAPVTGSACWDPPYRE', 'VPRVGGPEAPVTGSACWDDPREYPE', self.linked); self.assertIn(23, [p.get(20), *u.get(20, [])]); self.assertIn(20, p)

    def test_an_extra_residue_in_a_linked_part_is_marked(self):
        p, u, _ = self.place('TKADNHLLEDSLLCAQDCSCGFM', 'TKADNHLLEDSLLCAQDCSCILFSGF', self.linked); self.assertTrue(22 not in p or None in u.get(22, []), (p.get(22), u))
        p, u, _ = self.place('VGLLANENPEEDPRMRTLRAKFK', 'GLRGTHLANENPPEDPRMRTLRAKFK', self.linked); self.assertTrue(0 not in p or None in u.get(0, []), (p.get(0), u))

    def test_a_relative_with_a_variable_part_gets_no_marks(self):
        half = ''.join('C' if n % 2 else x for n, x in enumerate(self.nat[300:340])); p, u, _ = self.place(half + self.CORE, self.nat[300:340] + 'WW' + self.CORE, None); self.assertFalse([i for i in u if None in u[i]]); self.assertEqual(p[0], 1)
        parts = [self.CORE, self.nat[300:340], self.CORE[::-1]]; own = parts[0] + 'C' * 30 + parts[1][30:] + parts[2]            # the variable part is inside
        p, u, _ = self.place('WHC' + own, 'DEF' + ''.join(parts), None); self.assertFalse({0, 1, 2} & set(u))

    def test_no_place_outside_the_reference(self):
        for own in ('WWWWWWM' + self.nat[4:80], 'WWWWWWWWWWWWM' + self.nat[4:80]):
            p, u, _ = self.place(own, self.nat, None); self.assertTrue(all(0 < q <= 600 for q in p.values())); self.assertEqual(len(set(p.values())), len(p))

    def test_a_piece_between_two_clear_stretches_stays(self):
        '''Control: that is not an end.'''
        nat = self.nat[:200] + 'WHC' + self.nat[203:]; p, u, _ = self.place(nat[100:160] + 'WHC' + nat[300:380], nat, self.linked); q, v, _ = self.place(nat[100:160] + nat[300:380], nat, self.linked)
        self.assertEqual([p[i] for i in range(60)], list(range(101, 161))); self.assertEqual([p[i] for i in range(60, 63)], [201, 202, 203])

    def test_four_equal_letters_with_two_different_are_not_clear(self):
        p, u, _ = self.place('WH' + 'DD' + 'CG' + self.nat[300:380], self.nat[:20] + 'WHTTCG' + self.nat[26:], self.linked); self.assertEqual([p[i] for i in range(6)], list(range(295, 301))); self.assertEqual(u[0], [21, None])

    def test_labels_that_are_missing(self):
        p, u, _ = self.qc.place_polymer('GSHC' + self.nat[300:380], self.nat, self.linked, [None] * 4 + list(range(5, 85))); self.assertTrue(all(None in u[i] for i in range(4)))
        p, u, _ = self.qc.place_polymer('GSH' + self.nat[300:380], self.nat, self.linked, [None] * 3 + list(range(4, 84))); self.assertTrue(all(None in u.get(i, []) for i in range(3)))

    def test_two_residues_never_get_one_place(self):
        """The piece repeats the letters before a noted linker, and there are fewer free places than residues."""
        nat = self.nat[:30] + 'AWTTAGAW' + 'AWS' + self.nat[50:110]; told = dict(notes={39: 'linker'}, parts=[('UniProt P1', 1, 38), ('UniProt P1', 40, 103)])
        p, u, _ = self.place(self.nat[:30] + 'AWTTAGAW' + 'H' + 'AGAW' + self.nat[50:110], nat, told); self.assertEqual([p[i] for i in range(38)], list(range(1, 39))); self.assertEqual(len(set(p.values())), len(p))

    def test_small_cases_found_by_random_search(self):
        """Each one needs one part of the repair: residue, its place, the other places offered."""
        itself, linked = (lambda n, **notes: dict(notes={}, parts=[('PDB 1XYZ', 1, n)])), (lambda n, *at: dict(notes={i: 'linker' for i in at}, parts=[('UniProt P1', 1, n)]))
        for own, nat, told, expected in (
                ('RCICLAKTDDFGWDQCTGRRMRLM', 'KCICLAKTDDFGWDQCTGRRYMRLKEEG', itself(24), {23: (25, [28, None])}),                      # an earlier offer is kept
                ('MLQQWCFSFLHGGVHWGKAHWVGNQINMDM', 'LQQWCFSFLHGGVHWGAAHWVGNQRINM', None, {29: (None, [28])}),                       # a skipped residue keeps its offer
                ('LQMTLIQASEPSGEHQLMNRPQVIQGQAA', 'ASSFRTLFQASEPCGEHQLENRPQVIPPLFYLQYQG', linked(29, 1, 4), {28: (31, [36, None])}),       # an earlier "or none" is kept
                ('RPIFPHFRCVTIPHRCEKFFQQWADHF', 'KGTAVDDVIRPIFPHFRCVTIPHRCEKFFQDHFQWATV', linked(27), {25: (32, [37, 38, None])}),           # the same with few letters that differ
                ('MGREGIYEVSC', 'CGREGIYEVEHFATC', linked(11), {9: (14, [10]), 10: (15, None)}),                                       # too few residues to judge by
                ('MGSPGGVSVNFQDRPKSVVQFYSFAKYRHQHMNKSN', 'FFGKHNELNMGSPCRCFCNFQDRPGSVVQFYSFAKYRHQHMNKANMIGEVYP', dict(itself(36), notes={1: 'linker'}), {i: (i + 10, None) for i in range(1, 5)})):      # four equal letters first: no tag
            with self.subTest(own=own):
                p, u, _ = self.place(own, nat, told); self.assertEqual({i: (p.get(i), u.get(i)) for i in expected}, expected)

    def test_an_earlier_place_without_an_equal_letter_stays_offered(self):
        """Two unknown residues before a noted linker, with one missing: the file cannot say which one."""
        core = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV'
        p, u, _ = self.place(core + 'XXSPN', core + 'CDEKPN', dict(notes={43: 'linker'}, parts=[('UniProt P1', 1, 42), ('UniProt P1', 44, 45)]))
        for i, true in ((40, 42), (41, 43)):
            self.assertIn(true, [p[i], *u.get(i, [])]); self.assertIn(i, u)

    def test_a_noted_residue_is_not_certain_only_because_the_end_was_drawn_in(self):
        own, nat = 'DKRPAESYTRMNIRIIYFHCPDRDWHDGR', 'DKRPAESYTRMNIRIIYFHCPDWRWHDGRP'
        p, u, _ = self.place(own, nat, dict(notes={n: 'linker' for n in range(25, 30)}, parts=[('UniProt P1', 1, 24)]))
        for i in range(24, 29):
            self.assertIn(None, u[i]) if i in p else None
        self.assertIn(28, p)
    def test_a_long_tag_does_not_make_its_own_protein_a_relative(self):
        """A 20-letter tag on a protein of 38 residues: with the tag, only two in three letters agree."""
        tag, nat = 'MGSSHHHHHHSSGLVPRGSH', self.nat[100:125] + self.nat[300:338]
        for own, ends in ((tag + nat[25:], range(20)), (nat[25:] + tag, range(38, 58))):
            reference = nat if ends[0] == 0 else nat[25:] + nat[:25]
            p, u, _ = self.place(own, reference, None)
            self.assertTrue(any(i in p for i in ends))
            for i in ends:
                self.assertTrue(i not in p or None in u.get(i, []), (i, p.get(i), u.get(i)))

    def test_an_unknown_first_residue_is_not_a_different_one(self):
        own = 'X' + self.nat[1:60]; p, u, _ = self.place(own, own + self.nat[60:90], None); self.assertEqual((p[0], u), (1, {}))
        own = 'XX' + self.nat[2:60]; p, u, _ = self.place(own, self.nat[:90], None); self.assertEqual(p[0], 1); self.assertNotIn(2, u)

    def test_seen_residues_without_labels(self):
        """A PDB-format file without links: pieces of a tag behind a break in the chain are marked, a piece that clearly fits is not."""
        from structqc import core as q
        nat = self.nat[:120]; core = nat[40:100]
        def seen(piece):
            own = piece + core; joined = [i != len(piece) - 1 for i in range(len(own))]
            p, _, u, _ = q._place(own, nat, None, None, joined, None, [(i + 1, '') for i in range(len(own))]); return p, u
        for piece in (nat[10] + 'W', nat[20:22] + 'W', nat[38] + 'W'):
            p, u = seen(piece)
            for i in range(len(piece)):
                self.assertTrue(i not in p or None in u.get(i, []), (piece, p.get(i), u.get(i)))
        for n in (6, 7, 8):
            p, u = seen(nat[10:10 + n]); self.assertEqual([p[i] for i in range(n)], list(range(11, 11 + n))); self.assertFalse([i for i in range(n) if None in u.get(i, [])])

    def test_a_longer_neighbor_does_not_remove_a_mark(self):
        p, u, _ = self.place('SSGASSGASSAAGSSGSGASSSASAS', 'SAAGGGSSGSGGSGASSGASSAAGSSGSGASSGASSAG', dict(notes={}, parts=[('UniProt P1', 14, 21)]))
        for i in (21, 22):
            self.assertIn(None, u[i])

    def test_a_noted_residue_that_moves_along_is_not_certain(self):
        core = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV'
        p, u, _ = self.place(core + 'WAPQHKLM', core + 'CDEFHKLMYTRSVNDEYTCWTPQHYYVRT', dict(notes={i: 'expression tag' for i in range(45, 49)}, parts=[('UniProt P1', 1, 44)]))
        for i in range(44, 48):
            self.assertTrue(i not in p or None in u.get(i, []), (i, p.get(i), u.get(i)))

    def test_a_relative_that_differs_between_its_clear_parts(self):
        """The clear parts agree by more than 80%, the whole span does not."""
        import random
        r = random.Random(4); own = list(self.nat[300:400])
        for n in range(30, 70):
            own[n] = 'C' if n % 3 else own[n]
        p, u, _ = self.place('WHC' + ''.join(own[:30] + own[33:67] + own[70:]), self.nat[290:410], None); self.assertIn(0, p)
        self.assertFalse([i for i in range(3) if None in u.get(i, [])])

    def test_a_long_unlinked_partner_is_not_laid_out_beside_the_protein(self):
        partner = 'WHCGS' * 20 + self.nat[50:53] + 'WHCGS' * 4; p, u, _ = self.place(partner + self.nat[300:420], self.nat, None)
        self.body(p, u, len(partner), 120, 301); self.assertTrue(all(None in u.get(i, []) for i in range(len(partner)) if i in p)); self.assertLess(sum(p.get(i) == 301 - len(partner) + i for i in range(len(partner))), 40)

    def test_a_tag_among_seen_residues_only(self):
        p, _, u, _ = self.qc._place('GSHC' + self.nat[300:380], self.nat, None, None, [True] * 83 + [False], None, None)
        self.body(p, u, 4, 80, 301); self.assertTrue(all(None in u[i] for i in range(4) if i in p)); self.assertIn(3, p)

    def test_a_true_far_end_stays(self):
        """Control: eight equal letters are certain with or without a link, five with one, as before."""
        for told in (self.linked, self.itself):
            p, u, _ = self.place(self.nat[20:28] + self.nat[300:380], self.nat, told); self.assertEqual([p[i] for i in range(8)], list(range(21, 29))); self.body(p, u, 8, 80, 301)
            self.assertFalse(u)
        p, u, _ = self.place(self.nat[20:25] + self.nat[300:380], self.nat, self.linked); self.assertEqual([p[i] for i in range(5)], list(range(21, 26))); self.assertFalse(u)

    def test_a_linked_end_with_three_other_letters_stays_certain(self):
        """Control: the file says these residues are the protein, changed."""
        p, u, w = self.place('GSH' + self.nat[300:380], self.nat, self.linked); self.assertEqual(([p[i] for i in range(3)], u, w), ([298, 299, 300], {}, {}))
        p, u, w = self.place('GSHC' + self.nat[300:380], self.nat, self.linked); self.assertEqual(([p[i] for i in range(4)], sorted(u), w), ([297, 298, 299, 300], [0, 1, 2, 3], {}))

    def test_a_related_reference_gets_no_marks(self):
        """Control: only half of the letters agree everywhere, so a differing end means nothing."""
        own = ''.join('C' if n % 2 == 0 else x for n, x in enumerate(self.nat[300:420])); p, u, _ = self.place(own, self.nat[295:425], None); self.assertFalse(u)
        for k in (3, 4):                               # stretches that still look clear, in a reference that is a relative all the same
            own = 'WHC' + ''.join('C' if n % k == 0 else x for n, x in enumerate(self.nat[300:420])); p, u, _ = self.place(own, self.nat, None); self.assertEqual([p[i] for i in range(4)], [298, 299, 300, 301]); self.assertFalse(u)

    def test_a_tail_without_room_is_left_alone_like_9s9t(self):
        """Control: extra residues before the last ones; those are not away from the rest in the reference."""
        nat = self.nat[:80] + 'DEDE'; p, u, _ = self.place(self.nat[:80] + 'WWWWWWW', nat, self.linked); self.body(p, {i: o for i, o in u.items() if i >= 80}, 0, 80, 1)
        p, u, _ = self.place(self.nat[:80] + 'WWWWDEDW', nat, self.linked); self.assertEqual([p.get(i) for i in range(80, 88)], [None] * 4 + [81, 82, 83, 84])


class LinkedEnds(unittest.TestCase):
    """The file links the end to a database, but to another form of the sequence than the one given."""

    @classmethod
    def setUpClass(cls):
        import random
        r = random.Random(62); cls.qc = core; cls.nat = 'M' + ''.join(r.choice('ADEFIKLNPQRTVY') for _ in range(399))      # no G, S, H, C, W

    def told(self, first, last, notes=None):
        return dict(notes=notes or {}, parts=[('UniProt P1', first, last)])

    def marked(self, letters, told, first, last, nat=None):
        p, u, w = self.qc.place_polymer(letters, nat or self.nat, told); return [i for i in range(first, last) if i in p and None not in u.get(i, [])], p, u, w

    def test_1whd(self):
        own = 'GSSGSSGEGDPENGEKLQITIRRGKDGFGFTICCDSPVRVQAVDSGGPAERAGLQQLDTVLQLNERPVEHWKCVELAHEIRSCPSEIILLVWRVSGPSSG'
        nat = 'MNRFNGLCKVCSERRYRQITIRRGKDGFGFTICCDSPVRVQAVDSGGPAERAGLQQLDTVLQLNERPVEHWKCVELAHEIRSCPSEIILLVWRVVPQIKPGPDGGVLRRA'
        told = self.told(8, 94, {n: 'cloning artifact' for n in (*range(1, 8), *range(95, 101))}); sure, p, u, w = self.marked(own, told, 7, 17, nat)
        self.assertEqual(sure, []); self.assertEqual([p[i] for i in range(7, 94)], list(range(8, 95))); self.assertFalse(set(range(17, 94)) & set(u)); self.assertEqual(len(w), 13)

    def test_1whd_from_the_seen_residues_alone(self):
        own, nat = 'EGDPENGEKL' + self.nat[17:120], self.nat; n = len(own)
        _, _, u, _ = self.qc._place(own, nat, [None] * n, None, [True] * (n - 1) + [False], self.told(8, 7 + n), [(i + 8, '') for i in range(n)])
        self.assertTrue(all(None in u.get(i, []) for i in range(10))); self.assertFalse(set(range(10, n)) & set(u))

    def test_both_ends(self):
        for size in (4, 6, 15, 30):
            end = ('GSHCWCSGHWCGSSHCWHGCSWHHGCSWCH')[:size]
            with self.subTest(size=size):
                own = end + self.nat[100:220]; sure, p, u, _ = self.marked(own, self.told(1, len(own)), 0, size); self.assertEqual(sure, []); self.assertFalse(set(range(size, len(own))) & set(u))
                own = self.nat[100:220] + end; sure, p, u, _ = self.marked(own, self.told(1, len(own)), 120, len(own)); self.assertEqual(sure, []); self.assertFalse(set(range(120)) & set(u))

    def test_an_end_scattered_over_the_reference(self):
        end = self.nat[20:23] + 'GSH' + self.nat[40:43] + 'CWC' + self.nat[60:62] + 'HG'      # pieces that agree by chance: 8 of 16
        own = end + self.nat[200:330]; sure, _, u, _ = self.marked(own, self.told(1, len(own)), 0, len(end)); self.assertEqual(sure, []); self.assertFalse(set(range(len(end), len(own))) & set(u))

    def test_residues_without_a_place_count(self):
        nat = self.nat[100:]; own = 'GS' + 'HCWC' + nat[:120]; p, u, _ = self.qc.place_polymer(own, 'AD' + nat, self.told(1, len(own)))
        self.assertTrue(any(i not in p for i in range(6))); self.assertTrue(all(None in u.get(i, []) for i in range(6) if i in p), (p.get(0), u))

    def test_up_to_three_different_letters_stay_unmarked(self):
        '''Control: ordinary changes at a linked end.'''
        for size in (1, 2, 3):
            own = 'GSH'[:size] + self.nat[100 + size:220]; sure, *_ = self.marked(own, self.told(1, 120), 0, size); self.assertEqual(sure, list(range(size)))

    def test_changes_inside_stay_unmarked(self):
        '''Control: the protein goes on beyond them.'''
        own = self.nat[100:140] + 'GSHCWG' + self.nat[146:220]; _, _, u, _ = self.marked(own, self.told(1, 120), 0, 120); self.assertEqual(u, {})

    def test_a_noted_residue_is_not_counted(self):
        '''Control: three changes beside a noted residue are still only three.'''
        own = 'M' + 'GSH' + self.nat[103:220]; sure, *_ = self.marked(own, self.told(1, len(own), {1: 'initiating methionine'}), 1, 4); self.assertEqual(sure, [1, 2, 3])

    def test_a_perfect_end_beside_an_insertion_stays_unmarked(self):
        '''Control: seven equal letters are the protein, whatever stands between them and the rest.'''
        nat = 'YLIFNSKKAVALTDRVNSDKDTGKYTYKLRLGIDIYVN'
        for more in ('GSG', 'GSGS', 'GSGSGS'):
            _, _, u, _ = self.marked('YLIFNSK' + more + nat[7:], self.told(1, 38 + len(more)), 0, 7, nat); self.assertFalse(set(range(7)) & set(u), more)

    def test_pieces_scattered_to_far_places_are_not_certain(self):
        """Seen residues only, all bonded: two short pieces that agree far away, with fewer than four other letters."""
        own = self.nat[30:33] + 'G' + self.nat[80:83] + 'H' + self.nat[200:320]; n = len(own); told = self.told(1, n)
        def run(joined): return self.qc._place(own, self.nat, [None] * n, None, joined, told, [(i + 1, '') for i in range(n)])
        p, _, u, _ = run([True] * (n - 1) + [False]); self.assertTrue(all(None in u.get(i, []) for i in range(8) if i in p), u)
        cut = [i not in (2, 6, n - 1) for i in range(n)]; p, _, u, _ = run(cut)          # with breaks in the chain such jumps are ordinary
        self.assertFalse([i for i in range(8) if None in u.get(i, [])], u)

    def test_unknown_letters_of_the_reference_are_not_counted(self):
        """Control: three different letters and one the reference does not know."""
        own, nat = 'LIGRHAPEKGIWRRCLGDTCGSKWEYSCRECSAQ', 'CVRSYLCTXVCHAPEKGIWRRCLGDTCGSKWEYSCRECSAQLCP'
        _, _, u, _ = self.marked(own, self.told(1, 34), 0, 4, nat); self.assertFalse([i for i in range(4) if None in u.get(i, [])], u)

    def test_a_noted_residue_among_the_seen_ones_is_not_a_misfit(self):
        '''Control.'''
        own, nat = 'FFGCCINSRCFMWVVSQQHQQYGEIICAAPEHDF', 'YMCPAAPXINSRCFMWVVSQQHQQYGEIICAAPEHDFEWQRIMT'; n = len(own)
        _, _, u, _ = self.qc._place(own, nat.replace('X', '?'), [None] * n, None, [True] * (n - 1) + [False], self.told(1, n, {(2, ''): 'linker'}), [(i + 1, '') for i in range(n)])
        self.assertFalse([i for i in (2, 3) if None in u.get(i, [])], u)

    def test_which_piece_beside_an_insertion_keeps_its_trust(self):
        """Six equal letters and at most one different; the inserted four alone are enough misfits."""
        nat = self.nat[100:]
        for size, at, kept in ((5, (), False), (6, (), True), (8, (3,), True), (9, (3, 5), False)):
            with self.subTest(size=size, different=len(at)):
                own = ''.join('W' if i in at else a for i, a in enumerate(nat[:size])) + 'GHGH' + nat[size:120]; _, p, u, _ = self.marked(own, self.told(1, len(own)), 0, size, nat)
                self.assertEqual([p.get(i) for i in range(size)], list(range(1, size + 1))); self.assertEqual([None in u.get(i, []) for i in range(size)], [not kept] * size)

    def test_a_jump_counts_as_two_misfits(self):
        """Seven residues with two different letters, then five residues of the reference are missing."""
        own = ''.join('W' if i in (2, 4) else a for i, a in enumerate(self.nat[100:107])) + self.nat[112:220]; _, p, u, _ = self.marked(own, self.told(1, len(own)), 0, 7)
        self.assertEqual([p[i] for i in range(7)], list(range(101, 108))); self.assertTrue(all(None in u.get(i, []) for i in range(7)), u)

    def test_two_ends_are_judged_apart(self):
        own = 'GSHCWG' + self.nat[100:220] + 'GH'; n = len(own); _, _, u, _ = self.marked(own, self.told(1, n), 0, n); self.assertTrue(all(None in u.get(i, []) for i in range(6))); self.assertFalse([i for i in range(6, n) if None in u.get(i, [])])

    def test_unknown_letters_are_not_counted(self):
        '''Control: X is neither equal nor different.'''
        own = 'GXXXSH' + self.nat[106:220]; plain = self.marked(own, None, 0, 6); sure, _, u, _ = self.marked(own, self.told(1, len(own)), 0, 6); self.assertTrue({0, 4, 5} & set(sure), u)


def test_unknown_letters_alone_do_not_make_an_end_look_like_a_tag():
    nat = 'MQFFTRFAFLNAKTVEDPYRALIKQNDETVAYFPLRKTIEDANVLQFYRTPKEADLIVNQ'
    for n in (2, 4, 8):
        places, open_, _ = core.place_polymer('X' * n + nat[n:], nat, None)
        assert [places[i] for i in range(60)] == list(range(1, 61)) and open_ == {}


# --- the same on whole files ---

def _open(found):
    return [None in x.get('sequence_index_alternatives', []) for x in found['residues']]


def test_a_linked_end_of_another_form_is_marked_in_the_result(tmp_path):
    path, seq = _gapped(tmp_path, missing=[]); _with_links(path, (1, 34, 'P1'))
    other = ''.join('W' if c != 'W' else 'P' for c in seq[:8])                       # none of the first eight letters agrees
    found = analyze(path, reference_sequence=other + seq[8:], chain='A')
    assert [x['sequence_index'] for x in found['residues']] == list(range(1, 35)) and _open(found) == [True] * 8 + [False] * 26


def test_an_unlinked_end_that_looks_like_a_tag_is_marked_in_the_result(tmp_path):
    path, seq = _gapped(tmp_path, missing=[])
    other = ''.join('W' if c != 'W' else 'P' for c in seq[:3])
    found = analyze(path, reference_sequence=other + seq[3:], chain='A')
    assert _open(found) == [True] * 3 + [False] * 31


def test_the_protein_itself_gets_no_mark_in_the_result(tmp_path):
    path, seq = _gapped(tmp_path, missing=[]); _with_links(path, (1, 34, 'P1'))
    found = analyze(path, reference_sequence='W' * 12 + seq + 'W' * 12, chain='A')
    assert [x['sequence_index'] for x in found['residues']] == list(range(13, 47)) and not any(_open(found))
