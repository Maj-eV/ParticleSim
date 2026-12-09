import sys
import subprocess


def main(ppd, bs, **kwargs):
    subprocess.run(["pixi","run","start",ppd,bs], check=False)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SyntaxError("Insuficient arguments. Expected: 3   Got:", len(sys.argv))
    if len(sys.argv) != 3:
        main(sys.argv[1], sys.argv[2], **dict(arg.split('=') for arg in sys.argv[3:]))
    else:
        main(sys.argv[1], sys.argv[2])
