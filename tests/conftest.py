import os
import sys

# always test the repo's src, not whatever CrunchSnaps happens to be installed
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
