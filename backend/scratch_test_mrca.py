import sys

class TreeNode:
    def __init__(self, name=None, branch_length=None):
        self.name = name
        self.branch_length = branch_length
        self.children = []
        self.parent = None
        self.metadata = {}

    def is_leaf(self):
        return len(self.children) == 0

    def add_child(self, child):
        child.parent = self
        self.children.append(child)

def _get_all_nodes(node):
    res = [node]
    for c in node.children:
        res.extend(_get_all_nodes(c))
    return res

def reroot(root: TreeNode, outgroup_name: str) -> TreeNode:
    target_names = {name.strip() for name in outgroup_name.split(',') if name.strip()}
    
    all_nodes = _get_all_nodes(root)
    actual_names = {n.name for n in all_nodes if n.is_leaf() and n.name in target_names}
    
    if not actual_names:
        return root
        
    outgroup_node = None
    if len(actual_names) == 1:
        target = list(actual_names)[0]
        for n in all_nodes:
            if n.is_leaf() and n.name == target:
                outgroup_node = n
                break
    else:
        def find_mrca(node: TreeNode):
            count = 1 if (node.is_leaf() and node.name in actual_names) else 0
            for child in node.children:
                mrca, c = find_mrca(child)
                if mrca:
                    return mrca, len(actual_names)
                count += c
            if count == len(actual_names):
                return node, count
            return None, count
            
        outgroup_node, _ = find_mrca(root)
        
    if not outgroup_node or outgroup_node.parent is None:
        return root
        
    path = []
    curr = outgroup_node
    while curr is not None:
        path.append(curr)
        curr = curr.parent
        
    new_root = TreeNode()
    P_out = path[1]
    
    bl = outgroup_node.branch_length or 0.0
    half_bl = bl / 2.0
    outgroup_node.branch_length = half_bl
    
    P_out.remove_child(outgroup_node)
    
    for i in range(1, len(path)-1):
        child = path[i]
        parent = path[i+1]
        parent.remove_child(child)
        child.add_child(parent)
        parent.branch_length = child.branch_length
        
    P_out.branch_length = half_bl
    
    new_root.add_child(outgroup_node)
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

# Build tree: (A, B), (C, D)
root = TreeNode("root")
n1 = TreeNode("n1")
n2 = TreeNode("n2")
root.add_child(n1)
root.add_child(n2)
a = TreeNode("A", 1.0)
b = TreeNode("B", 1.0)
n1.add_child(a)
n1.add_child(b)
n1.branch_length = 2.0

c = TreeNode("C", 1.0)
d = TreeNode("D", 1.0)
n2.add_child(c)
n2.add_child(d)
n2.branch_length = 2.0

new_root = reroot(root, "A, B")
for n in _get_all_nodes(new_root):
    if n.is_leaf():
        print("Leaf:", n.name, "parent:", n.parent.name if n.parent else "None")
    else:
        print("Node:", n.name, "parent:", n.parent.name if n.parent else "None")
