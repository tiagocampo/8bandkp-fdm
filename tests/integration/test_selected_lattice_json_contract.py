#!/usr/bin/env python3
"""Selected-field gap/reference evidence must retain scope and reject ambiguity."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    driver=Path(sys.argv[1]).resolve()
    for mode in range(6):
        with tempfile.TemporaryDirectory(prefix='selected_lattice_json_') as directory:
            subprocess.run([str(driver),str(mode)],cwd=directory,check=True,capture_output=True,text=True,timeout=10)
            text=(Path(directory)/'selected.json').read_text()
            doc=json.loads(text,parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))
            witness=doc['selected_field_lattice'];reference=witness['reference']
            assert doc['sentinel'] and witness['source']=='same_original_finite_wire_blocks'
            assert witness['original_blocks_modified'] is False
            assert witness['original_class_d_certified'] is False
            assert reference['scope']=='canonical_reference' and reference['physical_certificate'] is False
            if mode==0:
                assert witness['global_gap_certified'] and reference['resolved']
                assert witness['global_gap_eV']==[1.2345678901234567e-7,2.3456789012345678e-5]
                assert reference['sign_product']==-1
                assert reference['gap_eV'][0]<=witness['global_gap_eV'][0]-reference['phs_defect_bound_eV'][1]
                assert reference['gap_eV'][1]>=witness['global_gap_eV'][1]+reference['phs_defect_bound_eV'][1]
            else:
                assert reference['resolved'] is False and reference['sign_product']==0
                if mode in (1,4,5):
                    assert witness['global_gap_certified'] is False and witness['global_gap_eV'] is None
                if mode==2: assert reference['endpoints_certified'] is False
                if mode==3: assert reference['gap_certified'] is False
                if mode==4: assert witness['field_T'] is None
    print('PASS: selected-field JSON scope, endpoint round trips and five ambiguous/invalid cases')


if __name__=='__main__':main()
