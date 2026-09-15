import sys
sys.path.append('.')
from backend.mytrees import parse_newick, _get_all_nodes, TreeNode

def reroot(root: TreeNode, outgroup_name: str) -> TreeNode:
    outgroup_leaf = None
    all_nodes = _get_all_nodes(root)
    for n in all_nodes:
        if n.is_leaf() and n.name == outgroup_name:
            outgroup_leaf = n
            break
            
    if not outgroup_leaf or outgroup_leaf.parent is None:
        print("Outgroup not found or already root")
        return root
        
    path = []
    curr = outgroup_leaf
    while curr is not None:
        path.append(curr)
        curr = curr.parent
        
    new_root = TreeNode()
    P_out = path[1]
    
    bl = outgroup_leaf.branch_length or 0.0
    half_bl = bl / 2.0
    outgroup_leaf.branch_length = half_bl
    
    P_out.remove_child(outgroup_leaf)
    
    for i in range(1, len(path)-1):
        child = path[i]
        parent = path[i+1]
        parent.remove_child(child)
        child.add_child(parent)
        parent.branch_length = child.branch_length
        
    P_out.branch_length = half_bl
    
    new_root.add_child(outgroup_leaf)
    new_root.add_child(P_out)
    
    old_root = path[-1]
    if len(old_root.children) == 1 and old_root != new_root:
        only_child = old_root.children[0]
        old_root_parent = old_root.parent
        if old_root_parent:
            old_root_parent.remove_child(old_root)
            old_root_parent.add_child(only_child)
            only_child.branch_length = (only_child.branch_length or 0.0) + (old_root.branch_length or 0.0)
            
    return new_root

tree = parse_newick("(A:0.1,B:0.2,(C:0.3,D:0.4):0.5);")
print("Original:", tree.to_newick())
rtree = reroot(tree, "C")
print("Rerooted:", rtree.to_newick())
