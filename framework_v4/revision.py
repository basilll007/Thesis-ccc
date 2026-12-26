import run
from pathlib import Path
from resolved import all_models
if __name__=='__main__':
    run.all_models=all_models
    run.run(Path('work/cache'),Path('work/revision'),seed=241927,splits=50)

