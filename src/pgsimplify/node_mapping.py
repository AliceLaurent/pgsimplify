"""
The goal of node mapping is to make the link original and simplified graph.
For each original node, it will give the simplified node it is part of (and the subgraph if it is part of one) and the position in this node
"""
from gfagraphs import Graph
from collections import defaultdict
from pathlib import Path

from pgsimplify.utils import load_simplified_graph
from pgsimplify.offsets_in_gfa import compute_offsets

def map_nodes(original_graph: Graph, simplified_graph: Graph, subgraphs: dict[str, Graph]) -> list[tuple[str, str, int, int] | None]:
    """
    Create mapping dictionnary giving for each node of the original graph, the subgraph it is in (if any), the simplified node it is part of and the start and end positions of the orignanl node on the simplified one
    Parameter
    ----------
    original_graph : Graph
        The original graph
    simplified_graph : Graph
        The simplified graph
    subgraphs : dict[str, Graph]
        The subgraphs
    Returns
    -------
    dict[str, list[tuple[str, str, int, int]]]
        A mapping dictionnary giving for each node of the original graph positions informations on simplified graph
    """
    # Check if node IDs are consecutive integers starting from 1
    # If they are, we can use a list for the mapping to have them sorted in the mapping file, otherwise we use a dict to keep the mapping
    node_ids = list(original_graph.segments.keys())
    consecutive_ids = True
    try:
        node_ids_int = [int(node) for node in node_ids]
        consecutive_ids = (
            len(set(node_ids_int)) == len(node_ids_int)
            and set(node_ids_int) == set(range(1, len(node_ids) + 1))
        )
    except ValueError:
        consecutive_ids = False
    if consecutive_ids:
        node_mapping = [None] * (len(node_ids) + 1)
    else:
        node_mapping = {}

    # Check that both graphs have the same paths
    if set(original_graph.paths.keys()) != set(simplified_graph.paths.keys()):
        raise ValueError("Original and simplified graphs must have the same paths.")

    # Position mapping is computed for each path
    # Most (but not all) of the node will appear several times, but the result should be the same for any path
    for name, pdata in original_graph.paths.items():
        # If a node has multiple positions on a path, we keep track of the number of positions already processed
        multiple_positions_original_nodes = defaultdict(int)
        multiple_positions_simplified_nodes = defaultdict(int)
            
        # Variable to keep track of the position on simplified graoh (and inside subgraph if any)
        main_graph_path_index = 0
        subgraph_path_index = None
       
        # Course of the path in the original graph
        for node, _ in pdata['path']:

            # Get the position of the node on the original graph
            node_position_list = original_graph.segments[node]['PO'][name]
            if multiple_positions_original_nodes[node] >= len(node_position_list):
                raise ValueError(f"Path {name}: Node {node} has more positions than expected: {multiple_positions_original_nodes[node]} >= {len(node_position_list)}")
            node_position = node_position_list[multiple_positions_original_nodes[node]]
            # Handle the case of multiple positions for the same node on the same path
            if len(node_position_list) > 1:
                multiple_positions_original_nodes[node] += 1
            

            # Get node size
            node_size = node_position[1] - node_position[0]

            # Get the position of the node on the simplified graph
            main_graph_node = simplified_graph.paths[name]['path'][main_graph_path_index][0]
            main_graph_node_position_list = simplified_graph.segments[main_graph_node]['PO'][name]
            main_graph_node_position = main_graph_node_position_list[multiple_positions_simplified_nodes[main_graph_node]]

            # Check that the node position is inside the main graph node position
            if node_position[0] >= main_graph_node_position[0] and node_position[1] <= main_graph_node_position[1]:

                # If the main graph node is a subgraph, we need to get the position of the node inside the subgraph
                if main_graph_node in subgraphs:
                    # Handle the case of multiples walks of a same path in a subgraph 
                    if multiple_positions_simplified_nodes[main_graph_node] == 0:
                        subgraph_path_name = f"{name}@0"
                    else:
                        subgraph_path_name = f"{name}@{multiple_positions_simplified_nodes[main_graph_node]}"
                    if subgraph_path_name not in subgraphs[main_graph_node].paths:
                        raise ValueError(f"Path {subgraph_path_name} not found in subgraph {main_graph_node}.")

                    # If a new subgraph is entered, path index is set to 0.
                    if subgraph_path_index is None:
                        subgraph_path_index = 0

                    # Get the position of the node inside the subgraph
                    subgraph_node = subgraphs[main_graph_node].paths[subgraph_path_name]['path'][subgraph_path_index][0]
                    subgraph_node_position = subgraphs[main_graph_node].segments[subgraph_node]['PO'][subgraph_path_name][multiple_positions_simplified_nodes[main_graph_node] - 1]

                    # Compute node mapping
                    # if node == "23958":
                    #     print(f"Node {node} has original position {node_position} on path {name}, main graph node {main_graph_node} has position {main_graph_node_position} and subgraph node {subgraph_node} has position {subgraph_node_position}.")
                    # if node_position[2] == '-' :
                    #     node_map = (main_graph_node, subgraph_node, main_graph_node_position[0] + subgraph_node_position[1] - node_position[1], main_graph_node_position[0] + subgraph_node_position[1] - node_position[1] + node_size -1)
                    # else:
                    #     node_map = (main_graph_node, subgraph_node, node_position[0] - main_graph_node_position[0] - subgraph_node_position[0], node_position[0] - main_graph_node_position[0] - subgraph_node_position[0] + node_size -1)
                    
                    if node_position[2] == '+' :
                        np = node_position[0]
                    else:
                        np = node_position[1]
                    if subgraph_node_position[2] == '+' :
                        snp = subgraph_node_position[0]
                    else : 
                        snp = subgraph_node_position[1]
                    if main_graph_node_position[2] == '+' :
                        node_mapping_position = np - main_graph_node_position[0] - snp
                    else :
                        node_mapping_position = main_graph_node_position[0] + snp - np
                    node_map = (main_graph_node, subgraph_node, node_mapping_position, node_mapping_position + node_size -1)
                    # Update subgraph path index if the node position is at the end of the subgraph node position
                    if node_position[1] == subgraph_node_position[1] + main_graph_node_position[0]:
                        subgraph_path_index += 1
                else :
                    # If the main graph node is not a subgraph, the mapping is simpler
                    # if node_position[2] == '-':
                    #     node_map = ("-1", main_graph_node, main_graph_node_position[1] - node_position[1], main_graph_node_position[1] - node_position[1] + node_size -1)
                    # else:
                    #     node_map = ("-1", main_graph_node, node_position[0] - main_graph_node_position[0], node_position[0] - main_graph_node_position[0] + node_size -1)
                    if node_position[2] == '+' :
                        np = node_position[0]
                    else:
                        np = node_position[1]
                    if main_graph_node_position[2] == "+":
                        node_mapping_position = np - main_graph_node_position[0]
                    else :
                        node_mapping_position = main_graph_node_position[1] - np
                    node_map = ("-1", main_graph_node, node_mapping_position, node_mapping_position + node_size -1)
                        
                # Check that all paths give the same mapping for a node, if not, print a warning
                if consecutive_ids:
                    node_index = int(node)
                    if node_mapping[node_index] is not None and node_mapping[node_index] != node_map:
                        print(f"Warning: Node {node} has multiple mappings: {node_mapping[node_index]} and {node_map}.")
                else:
                    node_index = node
                    if node in node_mapping and node_mapping[node] != node_map:
                        print(f"Warning: Node {node} has multiple mappings: {node_mapping[node]} and {node_map}.")

                # Add mapping to the list/dictionnary of mappings
                node_mapping[node_index] = node_map

                # Update main graph path index if the node position is at the end of the main graph node position
                if node_position[1] == main_graph_node_position[1]:
                    main_graph_path_index += 1
                    subgraph_path_index = None
                    # Handle the case of multiple positions for the same node on the same path
                    if len(main_graph_node_position_list) > 1 :
                        multiple_positions_simplified_nodes[main_graph_node] += 1

            # Case were the node position is not inside the main graph node position (Should not happen)
            else:
                raise ValueError(f"On path {name}, node {node} position {node_position} is not within main graph node {main_graph_node} position {main_graph_node_position}.")
    return node_mapping

def write_node_mapping(node_mapping, output_file: str):

    with open(output_file, 'w') as f:
        f.write("original_node\tsimplified_node\tsubgraph_node\tstart_position\tend_position\n")

        if isinstance(node_mapping, list):
            iterator = enumerate(node_mapping)
        else:
            iterator = node_mapping.items()

        for original_node, mapping in iterator:
            if mapping is not None:
                simplified_node, subgraph_node, start_position, end_position = mapping

                f.write(
                    f"{original_node}\t{simplified_node}\t{subgraph_node}\t"
                    f"{start_position}\t{end_position}\n"
                )


def pipeline_node_mapping(original_graph_input_dir : str, simplified_graph_input_dir : str,output_file: str):
    """
    Pipeline to compute node mapping between original and simplified graph.
    Parameter
    ----------
    original_graph_input_dir : str
        The input directory of the original graph (gfa format)
    simplified_graph_input_dir : str
        The input directory of the simplified graph (gfa format + subgraphs in gfa format)
    output_file : str
        The output file path to save node mapping
    """
    # Load original graph and compute positions
    print("Loading original graph...")
    original_input_dir = Path(original_graph_input_dir)
    if original_input_dir.suffix == ".gfa":
        if not original_input_dir.exists():
            raise FileNotFoundError(f"Missing graph: {original_input_dir}")
        original_graph = Graph(str(original_input_dir), with_sequence=False)
    
    else :
        raise ValueError(
        "Input must be either an existing directory or a '.gfa' file."
    )

    print("Compute original graph offsets...")
    compute_offsets(
            graph=original_graph,
            subgraphs={},
    )

    # Load simplified graph and compute positions
    print("Loading simplified graph...")
    simplified_graph, subgraphs = load_simplified_graph(simplified_graph_input_dir, False)

    print("Compute simplified graph offsets...")
    compute_offsets(
            graph=simplified_graph,
            subgraphs=subgraphs,
        )

    for s in subgraphs.values():
        compute_offsets(
            graph=s,
            subgraphs={},
        )

    # Compute node mapping
    print("Computing node mapping...")
    node_mapping = map_nodes(original_graph, simplified_graph, subgraphs)

    # Write node mapping to file
    print("Writing node mapping to file...")
    write_node_mapping(node_mapping, output_file)

    
