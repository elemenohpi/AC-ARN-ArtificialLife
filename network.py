import networkx as nx
import matplotlib.pyplot as plt


def create_network(matrix, interaction_type):
    """
    Create a network from the interaction matrix.

    Parameters:
    - matrix: a list of lists where each element is a tuple (enh, inh)
    - interaction_type: 'enh' for enhancing network, 'inh' for inhibiting network

    Returns:
    - G: a networkx Graph object
    """
    G = nx.Graph()

    for i in range(len(matrix)):
        for j in range(len(matrix[i])):
            weight = matrix[i][j][0] if interaction_type == 'enh' else matrix[i][j][1]
            if weight != 0:
                G.add_edge(f"G{i+1}", f"G{j+1}", weight=weight)

    return G


def draw_network(G, title, type):
    """
    Draw the network using matplotlib.

    Parameters:
    - G: a networkx Graph object
    - title: title for the graph
    """
    pos = nx.spring_layout(G)  # positions for all nodes
    weights = nx.get_edge_attributes(G, 'weight')

    if type == "enh":
        nx.draw(G, pos, with_labels=True, node_color='orange',
                node_size=500, edge_color=list(weights.values()),
                width=3, edge_cmap=plt.cm.Reds)
    elif type == "inh":
        nx.draw(G, pos, with_labels=True, node_color='orange',
                node_size=500, edge_color=list(weights.values()),
                width=3, edge_cmap=plt.cm.Blues)
    plt.title(title)
    plt.show()


# # Example interaction matrix
# matrix = [[(0, 0), (0, 2), (2, 4), (3, 2), (1, 2), (0, 2), (1, 0)], [(3, 1), (0, 0), (3, 0), (4, 3), (4, 5), (4, 5), (6, 4)], [(1, 2), (2, 2), (0, 0), (0, 1), (3, 1), (1, 1), (0, 3)], [(0, 3), (4, 6), (2, 0), (0, 0), (1, 2), (2, 5), (5, 3)], [(2, 2), (5, 3), (3, 1), (3, 1), (0, 0), (4, 5), (4, 1)], [(2, 2), (4, 5), (3, 2), (3, 4), (6, 3), (0, 0), (4, 4)], [(2, 0), (3, 3), (1, 0), (3, 4), (1, 3), (3, 3), (0, 0)]]
#
#
# # Create enhancing and inhibiting networks
# enh_network = create_network(matrix, 'enh')
# inh_network = create_network(matrix, 'inh')
#
# # Draw the networks
# draw_network(enh_network, "Enhancing Interaction Network")
# draw_network(inh_network, "Inhibiting Interaction Network")
