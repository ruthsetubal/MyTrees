import sys
import copy
from typing import List, Optional

class TreeNode:
    def __init__(self, name=None):
        self.name = name
        self.children = []
        self.parent = None
        self.branch_length = None
        self.metadata = {}

    def add_child(self, child):
        self.children.append(child)
        child.parent = self

    def remove_child(self, child):
        self.children.remove(child)
        child.parent = None
        
    def clone(self):
        c = TreeNode(self.name)
        c.branch_length = self.branch_length
        for ch in self.children:
            c.add_child(ch.clone())
        return c

def _get_all_nodes(node: TreeNode) -> List[TreeNode]:
    res = [node]
    for c in node.children:
        res.extend(_get_all_nodes(c))
    return res

def _spr_apply_clone(p: TreeNode, t: TreeNode) -> Optional[TreeNode]:
    gp = p.parent
    if gp is None: return None
    sibs = [c for c in gp.children if c is not p]
    if len(sibs) != 1: return None
    sib = sibs[0]
    ggp = gp.parent

    gp.remove_child(p)
    if ggp is None:
        sib.parent = None
    else:
        ggp.remove_child(gp)
        ggp.add_child(sib)

    tparent = t.parent
    tparent.remove_child(t)
    new_internal = TreeNode()
    new_internal.add_child(t)
    new_internal.add_child(p)
    tparent.add_child(new_internal)

    r = p
    while r.parent is not None:
        r = r.parent
    return r

if __name__ == "__main__":
    t = TreeNode()
    t1 = TreeNode(); t1.add_child(TreeNode("A")); t1.add_child(TreeNode("B"))
    t2 = TreeNode(); t2.add_child(TreeNode("C")); t2.add_child(TreeNode("D"))
    t.add_child(t1); t.add_child(t2)
    
    nodes = _get_all_nodes(t)
    print(len(nodes))
