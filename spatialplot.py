import matplotlib.pyplot as plt
import numpy as np

def plot_gene_locations(enh_loc, inh_loc):
    # Check if both lists have the same length
    if len(enh_loc) != len(inh_loc):
        raise ValueError("Enhancer and inhibitor lists must be of the same length.")

    # Generate distinct colors for each gene
    colors = plt.cm.jet(np.linspace(0, 1, len(enh_loc)))

    for i, (enh, inh) in enumerate(zip(enh_loc, inh_loc)):
        # Plot enhancer location with triangle marker
        plt.scatter(enh[0], enh[1], color=colors[i], marker='^', label=f"G{i+1} Enh")
        # Plot inhibitor location with circle marker
        plt.scatter(inh[0], inh[1], color=colors[i], marker='o', label=f"G{i+1} Inh")

    plt.xlabel('X Coordinate')
    plt.ylabel('Y Coordinate')
    plt.title('Spatial Positions of Enhancers and Inhibitors for Each Gene')
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.show()
