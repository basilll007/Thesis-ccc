from simulate import run,Path
import sys
if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]),seed=442019,splits=50,reps=100)

