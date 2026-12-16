"""Run fm_LightGBM.py or fm_match_quality.py with a reduced training sample
and/or another training seed.

The event split of fm_LightGBM.split_event_ids (seed 571) is kept, and only the
first FRACTION of its (shuffled) train and validation events is used; the test
events are unchanged. With --train-seed S the ranker, the stage-2 classifier and
its cross-validation folds use seed S, while the event split stays the same.
Run from a run folder, as the scripts themselves:

    python studies/nhit/train_fraction.py 0.5 fm_LightGBM
    python studies/nhit/train_fraction.py 1.0 fm_match_quality --train-seed 3
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import fm_LightGBM as fm  # noqa: E402

fraction, script, extra = float(sys.argv[1]), sys.argv[2], sys.argv[3:]
split_seed = fm.RANDOM_SEED
train_seed = split_seed
if "--train-seed" in extra:
    i = extra.index("--train-seed")
    train_seed = int(extra[i + 1])
    del extra[i:i + 2]
full_split = fm.split_event_ids
full_load = fm.load_dataset


def reduced_split(event_ids, seed=split_seed, keys=None):
    train, validation, test = full_split(event_ids, split_seed, keys)
    return train[:int(len(train) * fraction)], validation[:int(len(validation) * fraction)], test


def load_with_fixed_split(config_file="./configs/ana_config.json", seed=None):
    return full_load(config_file, split_seed)


fm.split_event_ids = reduced_split
fm.load_dataset = load_with_fixed_split
fm.RANDOM_SEED = train_seed
if script == "fm_LightGBM":
    sys.argv = [script] + extra
    fm.main()
else:
    import fm_match_quality  # noqa: E402
    sys.argv = [script, "--seed", str(train_seed)] + extra
    fm_match_quality.main()
