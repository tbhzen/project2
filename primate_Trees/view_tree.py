import sys
from Bio import Phylo
import matplotlib.pyplot as plt

if len(sys.argv) != 2:
    print("Usage: python view_tree_axes.py <tree_file.nwk>")
    sys.exit(1)

nwk_file = sys.argv[1]
tree = Phylo.read(nwk_file, "newick")

# Create one figure and axes
fig, ax = plt.subplots(figsize=(10, 8))

# Pass the axes to Phylo.draw
Phylo.draw(tree, axes=ax, do_show=False)

# Draw
ax.set_title(f"Tree: {nwk_file}", fontsize=14)
plt.tight_layout()
plt.show()