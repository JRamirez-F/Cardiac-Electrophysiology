"""CP4.8b preflight: read-only native AVN electrolyte equation inventory.
Run in the existing cardiac_checkpoint_4_1 directory.
No simulations, model modifications or parameter selection are performed.
"""
import argparse
import hashlib
from pathlib import Path
import myokit
import run_checkpoint_4_7a_v2 as base

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path('.'))
    args = parser.parse_args()
    raw, meta, initial, parent = base.load(args.root)
    model = myokit.parse_model(raw.decode())
    model.validate()
    assert [v.qname() for v in model.states()] == meta['state_order']
    assert hashlib.sha256(raw).hexdigest() == meta['sha256']
    lines = [
        'CP4.8b READ-ONLY ELECTROLYTE PREFLIGHT',
        'Model SHA256: ' + meta['sha256'],
        'Myokit: ' + myokit.__version__,
        'State count: ' + str(len(initial)),
        'Cells: ' + ', '.join(meta['cells']),
        'All equations listed below; constants are native, not perturbation targets.',
        'Initial state values refer to the validated CP4.5-derived seed.',
        ''
    ]
    state_values = dict(zip(meta['state_order'], initial))
    for component in model.components():
        lines.append('[' + component.name() + ']')
        for v in component.variables(deep=True):
            flags = []
            if v.is_state():
                flags.append('STATE; initial=' + repr(state_values[v.qname()]))
            elif v.is_literal():
                flags.append('LITERAL')
            elif v.is_constant():
                flags.append('DERIVED_CONSTANT')
            else:
                flags.append('ALGEBRAIC')
            if v.binding():
                flags.append('binding=' + v.binding())
            lines.append(f'{v.qname()} | {v.unit()} | {"; ".join(flags)} | {v.rhs()}')
        lines.append('')
    output = args.root / 'checkpoint_4_8b_native_equations.txt'
    output.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print(f'Validated model with {len(initial)} states. No simulations run.')
    print('Equation inventory written to:', output.resolve())

if __name__ == '__main__':
    main()
