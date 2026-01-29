import sys
import yaml
import os

INPUT_FOLDER=sys.argv[1]
OUTPUT_FOLDER=sys.argv[2]

with open(f'{INPUT_FOLDER}/cfg.yaml', 'w') as f:
  d = {

    # It does nto work without '/'
    'input': INPUT_FOLDER + '/',
    'output': OUTPUT_FOLDER + '/',

    'save_configurations': False,
    'save_densities': False,

    'state': {
      'type': 'pbcs',
      'basis_cutoff': 1e-4,
      'n_gauge_angles': 20,
      'interpolation': 'constant',
    },

    'Z': 98,
    'N': 154,
    'z_split': 1.3,

    'n_sampling_loops': 1,
    'seed': 13,

    'n_batch':  13.,
    'burn_in_batches':  4.,
    'batch_size':  250.,
    'jump': 3000.,

    'spin_flip_rate': 0.1,
    'step_width': 1.,
  }

  yaml.dump(d, f)

