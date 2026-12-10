import sys
import subprocess
import argparse


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("ppd")
    parser.add_argument("bs")
    parser.add_argument("-e", "--element", type=str, default="water")
    parser.add_argument("-s", "--save", type=str, default="None")
    parser.add_argument("--not-display", dest="display", action="store_false")
    args = parser.parse_args()
    command = [
        "pixi",
        "run",
        "start",
        args.ppd,
        args.pb,
        args.element,
        args.save,
        str(args.display),
    ]
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
