import run
from pathlib import Path
from resolved import all_models
if __name__=='__main__':
    run.all_models=all_models
    run.run(Path('work/cache'),Path('work/precision'),seed=351725,splits=50,weighted=True)

