from pathlib import Path
from structqc.core import analyze

def test_linked_modified_residue_preserves_chemical_identity(tmp_path):
    rows=[]
    # Explicit peptide C-N connections; final PTR is isolated and must stay out.
    for i,(record,name,num,offset) in enumerate([('ATOM','ALA',1,0),('HETATM','PTR',2,3.9),('ATOM','GLY',3,7.8),('HETATM','PTR',99,40)]):
        for j,(atom,x,element) in enumerate([('N',0,'N'),('CA',1.3,'C'),('C',2.6,'C'),('O',3.0,'O')]):
            rows.append(f'{record:<6}{i*4+j+1:5d} {atom:^4} {name:3} A{num:4d}    {offset+x:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{20:6.2f}          {element:>2}')
    p=tmp_path/'modified.pdb';p.write_text('\n'.join(rows)+'\nEND\n')
    document=analyze(p,reference_sequence='AYG')
    records=document['residues']
    assert len(records)==3
    modified=next(r for r in records if r['resname']=='PTR')
    assert modified['chemical_component_id']=='PTR'
    assert modified['normalized_parent_component_id']=='TYR'
    assert modified['one_letter']=='Y'
    assert modified['sequence_normalization']=='explicit_modified_parent_v1'
    assert modified['auth_seq_id']==2 and modified['model_index']==0


def _chain(path, residues):
    """A straight chain. Each residue: record, name, number, x offset, atom names. N, CA and C sit 1.3 A apart."""
    rows, serial = [], 0
    for record, name, number, offset, atoms in residues:
        for atom, x in atoms.items():
            serial += 1
            rows.append(f'{record:<6}{serial:5d} {atom:^4} {name:3} A{number:4d}    {offset + x:8.3f}{0:8.3f}{0:8.3f}'
                        f'{1:6.2f}{20:6.2f}          {atom[0]:>2}')
    path.write_text('\n'.join(rows) + '\nEND\n')
    return analyze(path)['chain_summaries'][0]['chain_breaks']


FULL = {'N': 0.0, 'CA': 1.3, 'C': 2.6}
NO_C = {'N': 0.0, 'CA': 1.3}
FUSED = {'N1': 0.0, 'CA1': 1.0, 'C3': 2.6}  # a chromophore made of three residues has no N, CA and C of its own


def test_a_modified_residue_inside_the_chain_is_not_a_break(tmp_path):
    chain = [('ATOM', 'ALA', 1, 0, FULL), ('HETATM', 'CSO', 2, 3.9, FULL), ('ATOM', 'GLY', 3, 7.8, FULL)]
    assert _chain(tmp_path / 'a.pdb', chain) == 0


def test_a_real_gap_beside_a_modified_residue_is_still_a_break(tmp_path):
    chain = [('ATOM', 'ALA', 1, 0, FULL), ('HETATM', 'CSO', 2, 3.9, FULL), ('ATOM', 'GLY', 9, 30, FULL)]
    assert _chain(tmp_path / 'a.pdb', chain) == 1


def test_a_free_modified_residue_does_not_hide_a_gap(tmp_path):
    chain = [('ATOM', 'ALA', 1, 0, FULL), ('ATOM', 'GLY', 9, 30, FULL), ('HETATM', 'CSO', 99, 15, FULL)]
    assert _chain(tmp_path / 'a.pdb', chain) == 1


def test_a_gap_after_a_residue_without_its_c_atom_is_found(tmp_path):
    assert _chain(tmp_path / 'gap.pdb', [('ATOM', 'ALA', 1, 0, NO_C), ('ATOM', 'GLY', 9, 30, FULL)]) == 1
    assert _chain(tmp_path / 'joined.pdb', [('ATOM', 'ALA', 1, 0, NO_C), ('ATOM', 'GLY', 2, 3.8, FULL)]) == 0


def test_a_fused_chromophore_carries_the_chain(tmp_path):
    chain = [('ATOM', 'ALA', 64, 0, FULL), ('HETATM', 'CRO', 66, 3.9, FUSED), ('ATOM', 'GLY', 68, 7.8, FULL)]
    assert _chain(tmp_path / 'a.pdb', chain) == 0
