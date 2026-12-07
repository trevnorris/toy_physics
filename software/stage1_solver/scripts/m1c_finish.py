"""Perform final dependent analyses and wake the session for the figure and physics checks."""
from concurrent.futures import ThreadPoolExecutor
from m1c_dispatch import launch,finished
def main():
    finished("static-fits");finished("exterior-summary")
    launch("overview","m1c_overview.py")
    finished("spectra");finished("cas-comparison")
    # Keep publications separate from the post-inspection seal.
    launch("report","m1c_report.py")
    launch("figure","m1c_figure.py",cap=4)
if __name__=="__main__":main()
