import sys
import subprocess
import argparse


def main():
    if len(sys.argv) == 1:
            subprocess.run(["pixi", "run","start"], check=True)
    
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("ppd", nargs="?", default="10")
        parser.add_argument("bs", nargs="?", default="200")
        parser.add_argument("-e", "--element", type=str, default="water")
        parser.add_argument("-s", "--save", type=str, default="None")
        parser.add_argument("--not-display", dest="display", action="store_false")
        args = parser.parse_args()
    
        command = [
            "pixi",
            "run",
            "start",
            args.ppd,
            args.bs,
            args.element,
            args.save,
            str(args.display),
        ]
        subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
