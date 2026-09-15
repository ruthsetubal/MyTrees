/**
 * MyTrees Visualization Engine
 * Renders phylogenetic trees in SVG (Phylogram, Cladogram, Circular Radial)
 * Supports interactive node styling, swapping children, collapsing clades, and rerooting.
 */

(function(window) {
    'use strict';

    const MyTreesViz = {
        tree: null,
        layout: 'rectangular-cladogram', // rectangular-cladogram, rectangular-phylogram, slanted-cladogram, circular-phylogram, circular-cladogram
        widthScale: 1.0,
        heightScale: 1.0,
        labelSizeScale: 1.0,
        backgroundColor: '#ffffff',
        defaultBranchColor: '#111111',
        defaultBranchWidth: 1.8,
        alignTipLabels: true,          // FigTree style: align tip names on the right
        showGuideLines: true,          // FigTree style: subtle dotted lines to aligned labels
        italicTaxa: true,              // Format scientific binomial names in italics
        cleanTaxaNames: true,          // Replace '_' with space in taxon names
        showNodeDots: false,           // FigTree publication style: clean 90° miter joins without circles
        rootStemLength: 35,            // Horizontal stem branch anchoring the root
        tipMarkers: { show: false, shape: 'circle', color: '#111111', size: 3 },
        showScaleBar: false,
        selectedNode: null,
        nodeStyles: new Map(), // node -> { stroke, strokeWidth, strokeDasharray }
        collapsedNodes: new Set(), // Set of TreeNode objects that are collapsed
        labelsConfig: {
            showTaxa: true,
            taxaColor: '#111111',
            taxaSize: 12,
            taxaFont: "'Times New Roman', Times, serif",
            taxaWeight: '400',
            
            showBootstrap: true,
            bootstrapColor: '#111111',
            bootstrapSize: 10,
            bootstrapFont: "'Times New Roman', Times, serif",
            bootstrapWeight: '600',
            
            showBranchLength: false,
            branchLengthColor: '#555555',
            branchLengthSize: 9,
            branchLengthFont: "'IBM Plex Mono', monospace",
            branchLengthWeight: '400'
        },
        onNodeSelectedCallback: null
    };

    // Helper: Assign unique IDs to all nodes in the tree
    let nodeIndex = 0;
    function assignNodeIds(node) {
        if (!node.id) {
            node.id = 'node_' + (nodeIndex++);
        }
        for (const child of node.children) {
            assignNodeIds(child);
        }
    }

    MyTreesViz.initTree = function(tree) {
        nodeIndex = 0;
        assignNodeIds(tree);
        this.tree = tree;
        this.selectedNode = null;
        this.collapsedNodes.clear();
        this.nodeStyles.clear();
    };

    // ─── Undo support: capture/restore the full visual state ──────────────────
    MyTreesViz.snapshot = function() {
        return {
            tree: this.tree ? this.tree.clone() : null,
            nodeStyles: new Map(this.nodeStyles),
            labelsConfig: JSON.parse(JSON.stringify(this.labelsConfig)),
            backgroundColor: this.backgroundColor,
            defaultBranchColor: this.defaultBranchColor,
            defaultBranchWidth: this.defaultBranchWidth,
            alignTipLabels: this.alignTipLabels,
            showGuideLines: this.showGuideLines,
            italicTaxa: this.italicTaxa,
            cleanTaxaNames: this.cleanTaxaNames,
            showNodeDots: this.showNodeDots,
            rootStemLength: this.rootStemLength,
            tipMarkers: JSON.parse(JSON.stringify(this.tipMarkers)),
            showScaleBar: this.showScaleBar,
            widthScale: this.widthScale,
            heightScale: this.heightScale,
            labelSizeScale: this.labelSizeScale,
            layout: this.layout,
            collapsedIds: Array.from(this.collapsedNodes).map(n => n.id)
        };
    };

    MyTreesViz.restore = function(snap) {
        if (!snap) return;
        this.tree = snap.tree ? snap.tree.clone() : null;
        if (this.tree) { nodeIndex = 0; assignNodeIds(this.tree); }
        this.nodeStyles = new Map(snap.nodeStyles);
        this.labelsConfig = JSON.parse(JSON.stringify(snap.labelsConfig));
        this.backgroundColor = snap.backgroundColor;
        if (snap.defaultBranchColor) this.defaultBranchColor = snap.defaultBranchColor;
        if (snap.defaultBranchWidth) this.defaultBranchWidth = snap.defaultBranchWidth;
        if (snap.alignTipLabels !== undefined) this.alignTipLabels = snap.alignTipLabels;
        if (snap.showGuideLines !== undefined) this.showGuideLines = snap.showGuideLines;
        if (snap.italicTaxa !== undefined) this.italicTaxa = snap.italicTaxa;
        if (snap.cleanTaxaNames !== undefined) this.cleanTaxaNames = snap.cleanTaxaNames;
        if (snap.showNodeDots !== undefined) this.showNodeDots = snap.showNodeDots;
        if (snap.rootStemLength !== undefined) this.rootStemLength = snap.rootStemLength;
        if (snap.tipMarkers) this.tipMarkers = JSON.parse(JSON.stringify(snap.tipMarkers));
        this.showScaleBar = snap.showScaleBar;
        this.widthScale = snap.widthScale;
        this.heightScale = snap.heightScale;
        this.labelSizeScale = snap.labelSizeScale;
        this.layout = snap.layout;
        this.selectedNode = null;
        this.collapsedNodes = new Set();
        const byId = {};
        (function walk(n) { if (!n) return; byId[n.id] = n; n.children.forEach(walk); })(this.tree);
        (snap.collapsedIds || []).forEach(id => { if (byId[id]) MyTreesViz.collapsedNodes.add(byId[id]); });
    };

    // Helper: Calculate tree depths and heights for layouts
    function computeDepthsAndHeights(node, depth = 0, dist = 0.0) {
        node.depth = depth;
        node.distanceFromRoot = dist;
        
        let maxDepth = depth;
        let maxDist = dist;
        let leavesCount = (node.children.length === 0 || MyTreesViz.collapsedNodes.has(node)) ? 1 : 0;
        let height = 0;
        
        if (node.children.length > 0 && !MyTreesViz.collapsedNodes.has(node)) {
            let maxChildHeight = 0;
            for (const child of node.children) {
                const bl = child.branchLength !== null ? child.branchLength : 0.1;
                const res = computeDepthsAndHeights(child, depth + 1, dist + bl);
                maxDepth = Math.max(maxDepth, res.maxDepth);
                maxDist = Math.max(maxDist, res.maxDist);
                leavesCount += res.leavesCount;
                maxChildHeight = Math.max(maxChildHeight, child.height);
            }
            height = maxChildHeight + 1;
        }
        
        node.height = height;
        node.maxDepthBelow = maxDepth;
        node.maxDistBelow = maxDist;
        node.leavesCount = leavesCount;
        
        return { maxDepth, maxDist, leavesCount, maxHeight: height };
    }

    // Helper: Find Lowest Common Ancestor (LCA) of two nodes
    function findLCA(nodeA, nodeB) {
        const pathA = [];
        let curr = nodeA;
        while (curr) {
            pathA.push(curr);
            curr = curr.parent;
        }
        
        curr = nodeB;
        while (curr) {
            if (pathA.includes(curr)) {
                return curr;
            }
            curr = curr.parent;
        }
        return null;
    }

    // Helper: Get all leaves of a subtree
    function getLeaves(node, list = []) {
        if (node.children.length === 0 || MyTreesViz.collapsedNodes.has(node)) {
            list.push(node);
        } else {
            for (const child of node.children) {
                getLeaves(child, list);
            }
        }
        return list;
    }

    // Helper: Calculate absolute distance from a node to one of its leaves
    function getPathDistance(start, end) {
        const lca = findLCA(start, end);
        if (!lca) return Infinity;
        
        let dist = 0;
        let curr = start;
        while (curr !== lca) {
            dist += curr.branchLength || 0.0;
            curr = curr.parent;
        }
        curr = end;
        while (curr !== lca) {
            dist += curr.branchLength || 0.0;
            curr = curr.parent;
        }
        return dist;
    }

    // ─── Swap Children (Rotate Node) ───────────────────────────────────────────
    MyTreesViz.rotateNode = function(node) {
        if (node && node.children.length > 1) {
            node.children.reverse();
            return true;
        }
        return false;
    };

    // ─── Collapse/Expand Clade ─────────────────────────────────────────────────
    MyTreesViz.toggleCollapseClade = function(node) {
        if (!node || node.children.length === 0) return false;
        if (this.collapsedNodes.has(node)) {
            this.collapsedNodes.delete(node);
        } else {
            this.collapsedNodes.add(node);
            if (this.selectedNode === node || isDescendantOf(this.selectedNode, node)) {
                this.selectedNode = node;
            }
        }
        return true;
    };

    function isDescendantOf(childNode, parentNode) {
        if (!childNode) return false;
        let curr = childNode.parent;
        while (curr) {
            if (curr === parentNode) return true;
            curr = curr.parent;
        }
        return false;
    }

    // ─── Recursive Path Reversal for Rerooting ──────────────────────────────────
    function reversePath(node, newParent, newBranchLength) {
        const parent = node.parent;
        
        // Remove connection to old parent
        if (parent) {
            parent.removeChild(node);
        }
        
        // If there's an old parent, we reverse the link recursively
        if (parent) {
            reversePath(parent, node, node.branchLength);
        }
        
        // Add new parent as child
        if (newParent) {
            node.addChild(newParent);
            newParent.branchLength = newBranchLength;
        }
        
        // If we are at the old root and it now has only 1 child, we collapse it
        if (!parent && node.children.length === 1) {
            const onlyChild = node.children[0];
            node.removeChild(onlyChild);
            if (node.parent) {
                const nodeParent = node.parent;
                nodeParent.removeChild(node);
                nodeParent.addChild(onlyChild);
                onlyChild.branchLength = (onlyChild.branchLength || 0.0) + (node.branchLength || 0.0);
            } else {
                // It was the root, so the onlyChild is now the root
                onlyChild.parent = null;
                onlyChild.branchLength = null;
                MyTreesViz.tree = onlyChild;
            }
        }
    }

    // ─── Reroot Tree at Selected Node/Branch ────────────────────────────────────
    MyTreesViz.rerootAtNode = function(targetNode) {
        if (!targetNode || !targetNode.parent) return false; // Already root or invalid
        
        const parent = targetNode.parent;
        const totalBranchLength = targetNode.branchLength !== null ? targetNode.branchLength : 0.1;
        
        // We will insert a new root node directly on the branch between targetNode and parent
        const newRoot = new window.MyTreesEngine.TreeNode(null, null);
        newRoot.id = 'node_new_root_' + Math.floor(Math.random() * 10000);
        
        // Remove targetNode from parent
        parent.removeChild(targetNode);
        
        // Set new branch lengths (split original in half)
        targetNode.branchLength = totalBranchLength / 2.0;
        newRoot.addChild(targetNode);
        
        // Reverse parent path starting from parent
        reversePath(parent, newRoot, totalBranchLength / 2.0);
        
        // Update tree pointer
        this.tree = newRoot;
        assignNodeIds(this.tree);
        this.selectedNode = null;
        return true;
    };

    // ─── Midpoint Rooting ──────────────────────────────────────────────────────
    MyTreesViz.midpointRoot = function() {
        if (!this.tree) return false;
        
        // 1. Gather all leaves
        const leaves = [];
        function gatherLeaves(node) {
            if (node.children.length === 0) {
                leaves.push(node);
            } else {
                for (const c of node.children) gatherLeaves(c);
            }
        }
        gatherLeaves(this.tree);
        
        if (leaves.length < 2) return false;
        
        // 2. Find the pair of leaves with the maximum path distance (tree diameter)
        let maxDist = -1;
        let leafA = null;
        let leafB = null;
        
        for (let i = 0; i < leaves.length; i++) {
            for (let j = i + 1; j < leaves.length; j++) {
                const dist = getPathDistance(leaves[i], leaves[j]);
                if (dist > maxDist) {
                    maxDist = dist;
                    leafA = leaves[i];
                    leafB = leaves[j];
                }
            }
        }
        
        if (!leafA || !leafB || maxDist <= 0) return false;
        
        // 3. Find the exact midpoint of this path
        const targetMidpoint = maxDist / 2.0;
        
        // Trace path from leafA to leafB
        const lca = findLCA(leafA, leafB);
        const pathA = []; // from leafA up to LCA
        let curr = leafA;
        while (curr !== lca) {
            pathA.push(curr);
            curr = curr.parent;
        }
        
        const pathB = []; // from leafB up to LCA
        curr = leafB;
        while (curr !== lca) {
            pathB.push(curr);
            curr = curr.parent;
        }
        
        // Combine path: leafA -> ... -> LCA -> ... -> leafB
        const path = [...pathA, lca, ...pathB.reverse()];
        
        // Traverse path to find which branch contains the midpoint
        let accumulatedDist = 0.0;
        let midpointNode = null;
        let splitDist = 0.0;
        
        // The path array lists nodes. Path distance from leafA:
        // path[0] = leafA, path[1] = leafA's parent, etc.
        // The distance contribution is path[i].branchLength as we move from leafA towards leafB.
        // Wait, for nodes moving down from LCA to leafB, their branch lengths represent the branch leading to them.
        
        // Let's build a precise list of segments and their lengths
        const segments = []; // elements: { child, parent, length }
        
        // Upward path from leafA to LCA
        for (let i = 0; i < pathA.length; i++) {
            const child = pathA[i];
            const p = child.parent;
            segments.push({ child, parent: p, length: child.branchLength || 0.0 });
        }
        // Downward path from LCA to leafB
        const downPath = [lca, ...pathB];
        for (let i = 0; i < downPath.length - 1; i++) {
            const p = downPath[i];
            const child = downPath[i+1];
            segments.push({ child, parent: p, length: child.branchLength || 0.0 });
        }
        
        // Trace along segments from leafA (start of segments) to leafB
        let dist = 0.0;
        let chosenSeg = null;
        for (const seg of segments) {
            if (dist + seg.length >= targetMidpoint) {
                chosenSeg = seg;
                splitDist = targetMidpoint - dist; // distance from seg.child to midpoint
                break;
            }
            dist += seg.length;
        }
        
        if (!chosenSeg) {
            // Fallback: use the branch leading to LCA
            if (pathA.length > 0) {
                chosenSeg = { child: pathA[pathA.length-1], parent: lca, length: pathA[pathA.length-1].branchLength || 0.1 };
                splitDist = chosenSeg.length / 2;
            } else {
                return false;
            }
        }
        
        // 4. Reroot at the midpoint on the chosen branch!
        // We will insert a new root node on the branch between chosenSeg.child and chosenSeg.parent
        const childNode = chosenSeg.child;
        const parentNode = chosenSeg.parent;
        
        const newRoot = new window.MyTreesEngine.TreeNode(null, null);
        newRoot.id = 'node_midpoint_root_' + Math.floor(Math.random() * 10000);
        
        // Remove childNode from parentNode
        parentNode.removeChild(childNode);
        
        // Split distances
        childNode.branchLength = splitDist;
        newRoot.addChild(childNode);
        
        // Reverse parent path starting from parentNode
        const remainingLength = chosenSeg.length - splitDist;
        reversePath(parentNode, newRoot, remainingLength);
        
        this.tree = newRoot;
        assignNodeIds(this.tree);
        this.selectedNode = null;
        return true;
    };


    // ─── Tree Layout Coordinates Calculation ────────────────────────────────────
    MyTreesViz.calculateCoordinates = function(width, height) {
        if (!this.tree) return;

        // Scale-bar metrics (set for rectangular phylograms below)
        this._isPhylogram = false;
        this._pxPerDist = 0;

        // Reset details
        const info = computeDepthsAndHeights(this.tree);
        const maxDepth = info.maxDepth || 1;
        const maxDist = info.maxDist || 0.1;
        const maxHeight = info.maxHeight || 1;
        const totalLeaves = info.leavesCount || 1;

        const isCircular = this.layout.startsWith('circular');
        const isCladogram = this.layout.endsWith('cladogram') || this.layout === 'slanted-cladogram';
        const isSlanted = (this.layout === 'slanted-cladogram');

        if (!isCircular) {
            // ─── Rectangular & Slanted Layouts ───
            const stem = (this.rootStemLength !== undefined) ? this.rootStemLength : 35;
            const paddingLeft = 25;
            const paddingRight = 165 * this.labelSizeScale; // Spacing for leaf labels
            const paddingTop = 36;
            const paddingBottom = 40;

            const drawWidth = (width - paddingLeft - paddingRight) * this.widthScale;
            const drawHeight = (height - paddingTop - paddingBottom) * this.heightScale;
            const usableWidth = Math.max(60, drawWidth - stem);

            // Pixels per unit of evolutionary distance (used by the scale bar).
            this._isPhylogram = (!isCladogram && !isSlanted);
            this._pxPerDist = (maxDist > 0) ? (usableWidth / maxDist) : 0;
            this._alignedTipX = paddingLeft + stem + usableWidth;

            let leafIndex = 0;
            const self = this;

            function layoutPass(node) {
                // X position:
                if (isCladogram) {
                    // FigTree Cladogram height-based ranking: all terminal leaves reach usableWidth
                    const frac = (maxHeight > 0) ? (1.0 - node.height / maxHeight) : 0;
                    node.x = paddingLeft + stem + frac * usableWidth;
                } else if (isSlanted) {
                    // FigTree Slanted Cladogram: diagonal branches spaced by topological depth
                    const frac = (maxDepth > 0) ? (node.depth / maxDepth) : 0;
                    node.x = paddingLeft + stem + frac * (usableWidth * 0.82);
                } else {
                    // Phylogram: evolutionary distance
                    node.x = paddingLeft + stem + ((maxDist > 0) ? (node.distanceFromRoot / maxDist) : 0) * usableWidth;
                }

                if (node.children.length === 0 || self.collapsedNodes.has(node)) {
                    // Leaf node (or collapsed internal node treated as leaf)
                    node.y = paddingTop + (leafIndex / Math.max(1, totalLeaves - 1)) * drawHeight;
                    leafIndex++;
                } else {
                    // Internal node
                    let sumY = 0;
                    for (const child of node.children) {
                        layoutPass(child);
                        sumY += child.y;
                    }
                    node.y = sumY / node.children.length;
                }
            }

            layoutPass(this.tree);

        } else {
            // ─── Circular/Radial Layouts ───
            const centerX = width / 2;
            const centerY = height / 2;
            const maxRadius = (Math.min(width, height) / 2 - 100 * this.labelSizeScale) * Math.min(this.widthScale, this.heightScale);

            let leafIndex = 0;
            const self = this;

            function circularLayoutPass(node) {
                // Radius (R)
                if (isCladogram) {
                    const frac = (maxHeight > 0) ? (1.0 - node.height / maxHeight) : 0;
                    node.radius = frac * maxRadius;
                } else {
                    node.radius = (node.distanceFromRoot / maxDist) * maxRadius;
                }

                if (node.children.length === 0 || self.collapsedNodes.has(node)) {
                    // Leaf angle (distributed around the circle)
                    node.angle = (leafIndex / totalLeaves) * 2 * Math.PI - Math.PI / 2;
                    leafIndex++;
                } else {
                    // Internal node angle
                    for (const child of node.children) {
                        circularLayoutPass(child);
                    }
                    // Compute average angle of children (handling angle wrapping)
                    let sinSum = 0;
                    let cosSum = 0;
                    for (const child of node.children) {
                        sinSum += Math.sin(child.angle);
                        cosSum += Math.cos(child.angle);
                    }
                    node.angle = Math.atan2(sinSum, cosSum);
                }

                // Convert Polar to Cartesian
                node.x = centerX + node.radius * Math.cos(node.angle);
                node.y = centerY + node.radius * Math.sin(node.angle);
            }

            circularLayoutPass(this.tree);
        }
    };

    // ─── Render SVG ────────────────────────────────────────────────────────────
    MyTreesViz.render = function(svgElement) {
        if (!this.tree) return;

        const parent = svgElement.parentElement;
        const baseWidth = parent ? parent.clientWidth : 800;
        const baseHeight = parent ? parent.clientHeight : 550;
        // Aliases used by the circular drawing code below (matches the center
        // that calculateCoordinates uses). Without these, circular layouts threw
        // "width is not defined".
        const width = baseWidth, height = baseHeight;

        const scaledWidth = Math.max(baseWidth * this.widthScale, baseWidth);
        const scaledHeight = Math.max(baseHeight * this.heightScale, baseHeight);
        
        svgElement.style.width = `${scaledWidth}px`;
        svgElement.style.height = `${scaledHeight}px`;
        
        svgElement.setAttribute('viewBox', `0 0 ${scaledWidth} ${scaledHeight}`);
        svgElement.innerHTML = ''; // Clear SVG

        // Background rectangle (also captured by the SVG export)
        if (this.backgroundColor && this.backgroundColor !== 'transparent') {
            const bgRect = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
            bgRect.setAttribute('x', '0');
            bgRect.setAttribute('y', '0');
            bgRect.setAttribute('width', scaledWidth);
            bgRect.setAttribute('height', scaledHeight);
            bgRect.setAttribute('fill', this.backgroundColor);
            // Let clicks pass through to the SVG so clicking empty space deselects.
            bgRect.setAttribute('pointer-events', 'none');
            svgElement.appendChild(bgRect);
        }

        // Recompute positions. We pass the BASE width and height to calculateCoordinates 
        // because it multiplies by widthScale/heightScale internally for the tree paths.
        this.calculateCoordinates(baseWidth, baseHeight);

        // SVG Groups for logical order (background elements first, active paths, overlays, labels last)
        const gBranches = document.createElementNS('http://www.w3.org/2000/svg', 'g');
        const gCollapsedTriangles = document.createElementNS('http://www.w3.org/2000/svg', 'g');
        const gOverlays = document.createElementNS('http://www.w3.org/2000/svg', 'g');
        const gLabels = document.createElementNS('http://www.w3.org/2000/svg', 'g');
        const gNodes = document.createElementNS('http://www.w3.org/2000/svg', 'g');

        svgElement.appendChild(gBranches);
        svgElement.appendChild(gCollapsedTriangles);
        svgElement.appendChild(gOverlays);
        svgElement.appendChild(gLabels);
        svgElement.appendChild(gNodes);

        const self = this;

        // Recursive SVG elements rendering
        function draw(node) {
            const style = self.nodeStyles.get(node.id) || {
                stroke: self.defaultBranchColor || '#111111',
                strokeWidth: self.defaultBranchWidth || 1.8,
                strokeDasharray: 'none'
            };

            // Selected node highlight coloring
            const isSelected = (self.selectedNode === node);
            const activeColor = isSelected ? '#f06c53' : (style.stroke || self.defaultBranchColor || '#111111');
            const activeWidth = isSelected ? (style.strokeWidth || 1.8) + 2.0 : (style.strokeWidth || 1.8);
            const activeDash = style.strokeDasharray || 'none';

            // Draw root stem (horizontal trunk branch anchoring the tree)
            if (node === self.tree && !self.layout.startsWith('circular') && self.rootStemLength > 0) {
                const stemLine = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                stemLine.setAttribute('x1', node.x - self.rootStemLength);
                stemLine.setAttribute('y1', node.y);
                stemLine.setAttribute('x2', node.x);
                stemLine.setAttribute('y2', node.y);
                stemLine.setAttribute('stroke', activeColor);
                stemLine.setAttribute('stroke-width', activeWidth);
                stemLine.setAttribute('stroke-linecap', 'square');
                gBranches.appendChild(stemLine);
            }

            // Draw branch to children
            if (node.children.length > 0 && !self.collapsedNodes.has(node)) {
                for (const child of node.children) {
                    const childStyle = self.nodeStyles.get(child.id) || {
                        stroke: self.defaultBranchColor || '#111111',
                        strokeWidth: self.defaultBranchWidth || 1.8,
                        strokeDasharray: 'none'
                    };
                    const isChildSelected = (self.selectedNode === child);
                    const branchColor = isChildSelected ? '#f06c53' : (childStyle.stroke || self.defaultBranchColor || '#111111');
                    const branchWidth = isChildSelected ? (childStyle.strokeWidth || 1.8) + 2.0 : (childStyle.strokeWidth || 1.8);
                    const branchDash = childStyle.strokeDasharray || 'none';

                    if (self.layout === 'slanted-cladogram') {
                        // ─── Slanted / Triangular Cladogram Diagonal Branches ───
                        const dLine = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        dLine.setAttribute('x1', node.x);
                        dLine.setAttribute('y1', node.y);
                        dLine.setAttribute('x2', child.x);
                        dLine.setAttribute('y2', child.y);
                        dLine.setAttribute('stroke', branchColor);
                        dLine.setAttribute('stroke-width', branchWidth);
                        dLine.setAttribute('stroke-linecap', 'round');
                        if (branchDash !== 'none') dLine.setAttribute('stroke-dasharray', branchDash);
                        gBranches.appendChild(dLine);

                        // Invisible clickable overlay spanning diagonal branch
                        const dOverlay = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        dOverlay.setAttribute('x1', node.x);
                        dOverlay.setAttribute('y1', node.y);
                        dOverlay.setAttribute('x2', child.x);
                        dOverlay.setAttribute('y2', child.y);
                        dOverlay.setAttribute('stroke', 'transparent');
                        dOverlay.setAttribute('stroke-width', '12');
                        dOverlay.setAttribute('cursor', 'pointer');
                        dOverlay.addEventListener('click', (e) => {
                            e.stopPropagation();
                            self.selectNode(child);
                        });
                        gOverlays.appendChild(dOverlay);

                    } else if (!self.layout.startsWith('circular')) {
                        // ─── Rectangular Branch Paths (Crisp Miter Joins) ───
                        // 1. Vertical split connector at parent X
                        const vLine = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        vLine.setAttribute('x1', node.x);
                        vLine.setAttribute('y1', node.y);
                        vLine.setAttribute('x2', node.x);
                        vLine.setAttribute('y2', child.y);
                        vLine.setAttribute('stroke', activeColor);
                        vLine.setAttribute('stroke-width', activeWidth);
                        vLine.setAttribute('stroke-linecap', 'square');
                        if (activeDash !== 'none') vLine.setAttribute('stroke-dasharray', activeDash);
                        gBranches.appendChild(vLine);

                        // 2. Horizontal branch to child
                        const hLine = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        hLine.setAttribute('x1', node.x);
                        hLine.setAttribute('y1', child.y);
                        hLine.setAttribute('x2', child.x);
                        hLine.setAttribute('y2', child.y);
                        hLine.setAttribute('stroke', branchColor);
                        hLine.setAttribute('stroke-width', branchWidth);
                        hLine.setAttribute('stroke-linecap', 'square');
                        if (branchDash !== 'none') hLine.setAttribute('stroke-dasharray', branchDash);
                        gBranches.appendChild(hLine);

                        // 3. Invisible clickable overlay spanning parent -> child (horizontal branch)
                        const hOverlay = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        hOverlay.setAttribute('x1', node.x);
                        hOverlay.setAttribute('y1', child.y);
                        hOverlay.setAttribute('x2', child.x);
                        hOverlay.setAttribute('y2', child.y);
                        hOverlay.setAttribute('stroke', 'transparent');
                        hOverlay.setAttribute('stroke-width', '10');
                        hOverlay.setAttribute('cursor', 'pointer');
                        hOverlay.addEventListener('click', (e) => {
                            e.stopPropagation();
                            self.selectNode(child);
                        });
                        gOverlays.appendChild(hOverlay);

                        // Vertical connector overlay (maps clicks to parent split)
                        const vOverlay = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        vOverlay.setAttribute('x1', node.x);
                        vOverlay.setAttribute('y1', node.y);
                        vOverlay.setAttribute('x2', node.x);
                        vOverlay.setAttribute('y2', child.y);
                        vOverlay.setAttribute('stroke', 'transparent');
                        vOverlay.setAttribute('stroke-width', '10');
                        vOverlay.setAttribute('cursor', 'pointer');
                        vOverlay.addEventListener('click', (e) => {
                            e.stopPropagation();
                            self.selectNode(node);
                        });
                        gOverlays.appendChild(vOverlay);

                    } else {
                        // ─── Circular/Radial Branch Paths ───
                        const centerX = width / 2;
                        const centerY = height / 2;

                        // 1. Radial line from parent radius to child radius at child's angle
                        const rLine = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        const startX = centerX + node.radius * Math.cos(child.angle);
                        const startY = centerY + node.radius * Math.sin(child.angle);
                        rLine.setAttribute('x1', startX);
                        rLine.setAttribute('y1', startY);
                        rLine.setAttribute('x2', child.x);
                        rLine.setAttribute('y2', child.y);
                        rLine.setAttribute('stroke', branchColor);
                        rLine.setAttribute('stroke-width', branchWidth);
                        if (branchDash !== 'none') rLine.setAttribute('stroke-dasharray', branchDash);
                        gBranches.appendChild(rLine);

                        // Invisible clickable overlay for the radial branch
                        const rOverlay = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                        rOverlay.setAttribute('x1', startX);
                        rOverlay.setAttribute('y1', startY);
                        rOverlay.setAttribute('x2', child.x);
                        rOverlay.setAttribute('y2', child.y);
                        rOverlay.setAttribute('stroke', 'transparent');
                        rOverlay.setAttribute('stroke-width', '12');
                        rOverlay.setAttribute('cursor', 'pointer');
                        rOverlay.addEventListener('click', (e) => {
                            e.stopPropagation();
                            self.selectNode(child);
                        });
                        gOverlays.appendChild(rOverlay);
                    }

                    draw(child);
                }

                // If circular layout, draw the circular arc uniting all child angles
                if (self.layout.startsWith('circular')) {
                    const centerX = width / 2;
                    const centerY = height / 2;
                    const angles = node.children.map(c => c.angle);
                    const minAngle = Math.min(...angles);
                    const maxAngle = Math.max(...angles);

                    if (maxAngle - minAngle > 0.001) {
                        const pathData = describeArc(centerX, centerY, node.radius, minAngle, maxAngle);
                        const arcPath = document.createElementNS('http://www.w3.org/2000/svg', 'path');
                        arcPath.setAttribute('d', pathData);
                        arcPath.setAttribute('fill', 'none');
                        arcPath.setAttribute('stroke', activeColor);
                        arcPath.setAttribute('stroke-width', activeWidth);
                        if (activeDash !== 'none') arcPath.setAttribute('stroke-dasharray', activeDash);
                        gBranches.appendChild(arcPath);

                        // Invisible clickable arc overlay
                        const arcOverlay = document.createElementNS('http://www.w3.org/2000/svg', 'path');
                        arcOverlay.setAttribute('d', pathData);
                        arcOverlay.setAttribute('fill', 'none');
                        arcOverlay.setAttribute('stroke', 'transparent');
                        arcOverlay.setAttribute('stroke-width', '12');
                        arcOverlay.setAttribute('cursor', 'pointer');
                        arcOverlay.addEventListener('click', (e) => {
                            e.stopPropagation();
                            self.selectNode(node);
                        });
                        gOverlays.appendChild(arcOverlay);
                    }
                }
            }

            // Draw Collapsed Clade Triangle
            if (self.collapsedNodes.has(node)) {
                const leaves = getLeaves(node);
                const info = computeDepthsAndHeights(node);
                const maxDepth = info.maxDepth;
                const maxDist = info.maxDist || 0.1;

                let apexX = node.x;
                let apexY = node.y;
                let baseX, baseY1, baseY2;

                const style = self.nodeStyles.get(node.id) || { stroke: '#111111', strokeWidth: 1.8 };
                const triangleColor = isSelected ? '#f06c53' : style.stroke;
                const fillColor = isSelected ? 'rgba(240, 108, 83, 0.2)' : 'rgba(0, 0, 0, 0.08)';

                if (!self.layout.startsWith('circular')) {
                    const drawWidth = (width - 25 - (165 * self.labelSizeScale)) * self.widthScale;
                    const paddingLeft = 25;
                    const stem = (self.rootStemLength !== undefined) ? self.rootStemLength : 35;
                    
                    if (self.layout.endsWith('cladogram') || self.layout === 'slanted-cladogram') {
                        baseX = self._alignedTipX || (paddingLeft + stem + drawWidth);
                    } else {
                        baseX = paddingLeft + stem + (node.maxDistBelow / computeDepthsAndHeights(self.tree).maxDist) * (drawWidth - stem);
                    }

                    const padding = 15;
                    baseY1 = node.y - padding - (leaves.length * 2.5);
                    baseY2 = node.y + padding + (leaves.length * 2.5);

                    const polygon = document.createElementNS('http://www.w3.org/2000/svg', 'polygon');
                    polygon.setAttribute('points', `${apexX},${apexY} ${baseX},${baseY1} ${baseX},${baseY2}`);
                    polygon.setAttribute('fill', fillColor);
                    polygon.setAttribute('stroke', triangleColor);
                    polygon.setAttribute('stroke-width', isSelected ? '2.5' : '1.5');
                    polygon.setAttribute('cursor', 'pointer');
                    polygon.addEventListener('click', (e) => {
                        e.stopPropagation();
                        self.selectNode(node);
                    });
                    gCollapsedTriangles.appendChild(polygon);

                    // Add collapsed clade label (number of sequences)
                    const label = document.createElementNS('http://www.w3.org/2000/svg', 'text');
                    label.setAttribute('x', baseX + 10);
                    label.setAttribute('y', node.y + 4);
                    label.setAttribute('fill', '#111111');
                    label.setAttribute('font-size', '10px');
                    label.setAttribute('font-family', self.labelsConfig.taxaFont);
                    label.setAttribute('font-weight', '600');
                    label.textContent = `[${leaves.length} Táxons Colapsados]`;
                    gLabels.appendChild(label);

                } else {
                    // Circular collapsed clade
                    const centerX = width / 2;
                    const centerY = height / 2;
                    const maxRadius = (Math.min(width, height) / 2 - 100 * self.labelSizeScale) * Math.min(self.widthScale, self.heightScale);
                    const treeMaxDist = computeDepthsAndHeights(self.tree).maxDist || 0.1;
                    const treeMaxDepth = computeDepthsAndHeights(self.tree).maxDepth;

                    let baseRadius;
                    if (self.layout.endsWith('cladogram')) {
                        baseRadius = (maxDepth / treeMaxDepth) * maxRadius;
                    } else {
                        baseRadius = (node.maxDistBelow / treeMaxDist) * maxRadius;
                    }

                    const angleWidth = (leaves.length / computeDepthsAndHeights(self.tree).leavesCount) * Math.PI * 0.4 + 0.1;
                    const angle1 = node.angle - angleWidth / 2;
                    const angle2 = node.angle + angleWidth / 2;

                    const bx1 = centerX + baseRadius * Math.cos(angle1);
                    const by1 = centerY + baseRadius * Math.sin(angle1);
                    const bx2 = centerX + baseRadius * Math.cos(angle2);
                    const by2 = centerY + baseRadius * Math.sin(angle2);

                    const sectorPath = document.createElementNS('http://www.w3.org/2000/svg', 'path');
                    const d = `M ${apexX} ${apexY} L ${bx1} ${by1} A ${baseRadius} ${baseRadius} 0 0 1 ${bx2} ${by2} Z`;
                    sectorPath.setAttribute('d', d);
                    sectorPath.setAttribute('fill', fillColor);
                    sectorPath.setAttribute('stroke', triangleColor);
                    sectorPath.setAttribute('stroke-width', isSelected ? '2.5' : '1.5');
                    sectorPath.setAttribute('cursor', 'pointer');
                    sectorPath.addEventListener('click', (e) => {
                        e.stopPropagation();
                        self.selectNode(node);
                    });
                    gCollapsedTriangles.appendChild(sectorPath);

                    const labelX = centerX + (baseRadius + 15) * Math.cos(node.angle);
                    const labelY = centerY + (baseRadius + 15) * Math.sin(node.angle);
                    const label = document.createElementNS('http://www.w3.org/2000/svg', 'text');
                    label.setAttribute('x', labelX);
                    label.setAttribute('y', labelY + 3);
                    label.setAttribute('fill', '#111111');
                    label.setAttribute('font-size', '9px');
                    label.setAttribute('font-family', self.labelsConfig.taxaFont);
                    label.setAttribute('text-anchor', Math.cos(node.angle) > 0 ? 'start' : 'end');
                    label.textContent = `[${leaves.length} Táxons Colapsados]`;
                    gLabels.appendChild(label);
                }
            }

            // Draw Node Dot (optional circle at internal splits)
            if (node.children.length > 0 && !self.collapsedNodes.has(node)) {
                if (self.showNodeDots || isSelected) {
                    const dot = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
                    dot.setAttribute('cx', node.x);
                    dot.setAttribute('cy', node.y);
                    dot.setAttribute('r', isSelected ? '4.5' : '3');
                    dot.setAttribute('fill', isSelected ? '#f06c53' : (style.stroke || '#111111'));
                    dot.setAttribute('stroke', isSelected ? '#f06c53' : '#ffffff');
                    dot.setAttribute('stroke-width', '1');
                    dot.setAttribute('cursor', 'pointer');
                    dot.addEventListener('click', (e) => {
                        e.stopPropagation();
                        self.selectNode(node);
                    });
                    gNodes.appendChild(dot);
                }
            }

            // ─── Render Text Labels (Leaf names, Bootstrap, Branch length) ───
            const isLeaf = (node.children.length === 0 || self.collapsedNodes.has(node));

            // Tip markers (configurable shape / colour / size)
            if (isLeaf && self.tipMarkers.show && !self.collapsedNodes.has(node)) {
                const tm = self.tipMarkers;
                let marker;
                if (tm.shape === 'square') {
                    marker = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
                    marker.setAttribute('x', node.x - tm.size);
                    marker.setAttribute('y', node.y - tm.size);
                    marker.setAttribute('width', tm.size * 2);
                    marker.setAttribute('height', tm.size * 2);
                } else {
                    marker = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
                    marker.setAttribute('cx', node.x);
                    marker.setAttribute('cy', node.y);
                    marker.setAttribute('r', tm.size);
                }
                marker.setAttribute('fill', tm.color || '#111111');
                gNodes.appendChild(marker);
            }

            // 1. Leaf Labels (Taxa names)
            if (isLeaf && self.labelsConfig.showTaxa && node.name && !self.collapsedNodes.has(node)) {
                const text = document.createElementNS('http://www.w3.org/2000/svg', 'text');
                let displayName = node.name;
                if (self.cleanTaxaNames) {
                    displayName = displayName.replace(/_/g, ' ');
                }
                
                if (!self.layout.startsWith('circular')) {
                    if (self.alignTipLabels) {
                        const targetX = (self._alignedTipX || (node.x + 10));
                        // FigTree style: subtle dotted guide line from tip to aligned label
                        if (self.showGuideLines && node.x < targetX - 4) {
                            const guide = document.createElementNS('http://www.w3.org/2000/svg', 'line');
                            guide.setAttribute('x1', node.x + 4);
                            guide.setAttribute('y1', node.y);
                            guide.setAttribute('x2', targetX + 4);
                            guide.setAttribute('y2', node.y);
                            guide.setAttribute('stroke', '#b8c2cc');
                            guide.setAttribute('stroke-width', '0.9');
                            guide.setAttribute('stroke-dasharray', '2,3');
                            gBranches.appendChild(guide);
                        }
                        text.setAttribute('x', targetX + 10);
                        text.setAttribute('y', node.y + 4);
                        text.setAttribute('text-anchor', 'start');
                    } else {
                        text.setAttribute('x', node.x + 10);
                        text.setAttribute('y', node.y + 4);
                        text.setAttribute('text-anchor', 'start');
                    }
                } else {
                    // Position labels outwards radially
                    const angleDeg = node.angle * (180 / Math.PI);
                    const isRight = Math.cos(node.angle) > 0;
                    
                    let rotateAngle = angleDeg;
                    if (!isRight) rotateAngle += 180;

                    text.setAttribute('x', node.x + (isRight ? 10 : -10));
                    text.setAttribute('y', node.y + 3);
                    text.setAttribute('text-anchor', isRight ? 'start' : 'end');
                    text.setAttribute('transform', `rotate(${rotateAngle}, ${node.x}, ${node.y})`);
                }

                if (self.italicTaxa) {
                    text.setAttribute('font-style', 'italic');
                }
                text.setAttribute('fill', self.labelsConfig.taxaColor || '#111111');
                text.setAttribute('font-size', `${self.labelsConfig.taxaSize * self.labelSizeScale}px`);
                text.setAttribute('font-family', self.labelsConfig.taxaFont);
                text.setAttribute('font-weight', self.labelsConfig.taxaWeight);
                text.textContent = displayName;
                gLabels.appendChild(text);
            }

            // 2. Node Labels (Bootstrap / Support values) - FigTree style: above the branch
            const supportVal = (node.metadata && node.metadata.support !== undefined && node.metadata.support !== null)
                ? node.metadata.support
                : (node.metadata && node.metadata.bootstrap !== undefined && node.metadata.bootstrap !== null
                    ? node.metadata.bootstrap
                    : (node.metadata && node.metadata.parsimony_score !== undefined && !isLeaf
                        ? node.metadata.parsimony_score
                        : (node.name && !isLeaf ? node.name : null)));

            if (self.labelsConfig.showBootstrap && !isLeaf && supportVal !== null && node.parent) {
                const text = document.createElementNS('http://www.w3.org/2000/svg', 'text');

                if (self.layout === 'slanted-cladogram') {
                    const midX = (node.parent.x + node.x) / 2;
                    const midY = (node.parent.y + node.y) / 2 - 5;
                    text.setAttribute('x', midX);
                    text.setAttribute('y', midY);
                    text.setAttribute('text-anchor', 'middle');
                } else if (!self.layout.startsWith('circular')) {
                    // Positioned above the horizontal branch leading into this node
                    const branchMidX = (node.parent.x + node.x) / 2;
                    text.setAttribute('x', branchMidX);
                    text.setAttribute('y', node.y - 5);
                    text.setAttribute('text-anchor', 'middle');
                } else {
                    text.setAttribute('x', node.x - 5);
                    text.setAttribute('y', node.y - 5);
                    text.setAttribute('text-anchor', 'middle');
                }

                text.setAttribute('fill', self.labelsConfig.bootstrapColor || '#111111');
                text.setAttribute('font-size', `${self.labelsConfig.bootstrapSize * self.labelSizeScale}px`);
                text.setAttribute('font-family', self.labelsConfig.bootstrapFont);
                text.setAttribute('font-weight', self.labelsConfig.bootstrapWeight);
                text.textContent = supportVal;
                gLabels.appendChild(text);
            }

            // 3. Branch Length Labels
            if (self.labelsConfig.showBranchLength && node.parent && node.branchLength !== null) {
                const text = document.createElementNS('http://www.w3.org/2000/svg', 'text');
                const midX = (node.parent.x + node.x) / 2;
                const midY = (node.parent.y + node.y) / 2;

                if (!self.layout.startsWith('circular')) {
                    text.setAttribute('x', midX);
                    text.setAttribute('y', node.y + 13);
                    text.setAttribute('text-anchor', 'middle');
                } else {
                    const parentRad = node.parent.radius;
                    const childRad = node.radius;
                    const midRad = (parentRad + childRad) / 2;
                    const mx = width/2 + midRad * Math.cos(node.angle);
                    const my = height/2 + midRad * Math.sin(node.angle);
                    
                    text.setAttribute('x', mx);
                    text.setAttribute('y', my + 10);
                    text.setAttribute('text-anchor', 'middle');
                }

                text.setAttribute('fill', self.labelsConfig.branchLengthColor);
                text.setAttribute('font-size', `${self.labelsConfig.branchLengthSize * self.labelSizeScale}px`);
                text.setAttribute('font-family', self.labelsConfig.branchLengthFont);
                text.setAttribute('font-weight', self.labelsConfig.branchLengthWeight);
                text.textContent = node.branchLength.toFixed(4);
                gLabels.appendChild(text);
            }
        }

        draw(this.tree);

        // Scale bar (phylograms only — X maps to evolutionary distance)
        if (this.showScaleBar && this._isPhylogram && this._pxPerDist > 0) {
            drawScaleBar(svgElement, this._pxPerDist, scaledHeight);
        }

        // Event listener on SVG background to deselect when clicking outside nodes/branches
        svgElement.addEventListener('click', (e) => {
            if (e.target === svgElement) {
                self.selectNode(null);
            }
        });
    };

    // Helper: Describe circular arc path coordinates
    function describeArc(x, y, radius, startAngle, endAngle) {
        const startX = x + radius * Math.cos(startAngle);
        const startY = y + radius * Math.sin(startAngle);
        const endX = x + radius * Math.cos(endAngle);
        const endY = y + radius * Math.sin(endAngle);

        const largeArcFlag = endAngle - startAngle <= Math.PI ? '0' : '1';
        
        // Arc command: A rx ry x-axis-rotation large-arc-flag sweep-flag x y
        return `M ${startX} ${startY} A ${radius} ${radius} 0 ${largeArcFlag} 1 ${endX} ${endY}`;
    }

    // ─── Scale bar helpers (FigTree style) ───────────────────────────────────
    function niceNumber(x) {
        if (!(x > 0)) return 0;
        const exp = Math.floor(Math.log10(x));
        const f = x / Math.pow(10, exp);
        let nf;
        if (f < 1.5) nf = 1; else if (f < 3) nf = 2; else if (f < 7) nf = 5; else nf = 10;
        return nf * Math.pow(10, exp);
    }

    function drawScaleBar(svg, pxPerDist, svgHeight) {
        const ns = 'http://www.w3.org/2000/svg';
        const dist = niceNumber(100 / pxPerDist);
        if (!(dist > 0) || !isFinite(dist)) return;
        const lenPx = dist * pxPerDist;
        const x0 = 44, y0 = svgHeight - 25;
        const g = document.createElementNS(ns, 'g');
        g.setAttribute('class', 'figtree-scale-bar');

        const line = document.createElementNS(ns, 'line');
        line.setAttribute('x1', x0); line.setAttribute('y1', y0);
        line.setAttribute('x2', x0 + lenPx); line.setAttribute('y2', y0);
        line.setAttribute('stroke', '#111111'); line.setAttribute('stroke-width', '1.6');
        g.appendChild(line);

        [x0, x0 + lenPx].forEach(tx => {
            const t = document.createElementNS(ns, 'line');
            t.setAttribute('x1', tx); t.setAttribute('y1', y0 - 3.5);
            t.setAttribute('x2', tx); t.setAttribute('y2', y0 + 3.5);
            t.setAttribute('stroke', '#111111'); t.setAttribute('stroke-width', '1.6');
            g.appendChild(t);
        });

        const label = document.createElementNS(ns, 'text');
        label.setAttribute('x', x0 + lenPx / 2); label.setAttribute('y', y0 + 16);
        label.setAttribute('text-anchor', 'middle');
        label.setAttribute('fill', '#111111'); label.setAttribute('font-size', '11px');
        label.setAttribute('font-family', 'Times New Roman, Georgia, serif');
        label.textContent = String(dist);
        g.appendChild(label);
        svg.appendChild(g);
    }

    // ─── Select/Highlight Node & Dispatch Event ───────────────────────────────
    MyTreesViz.selectNode = function(node) {
        // Clicking the already-selected branch/node toggles the selection off.
        this.selectedNode = (node && node === this.selectedNode) ? null : node;

        // Redraw to show selection immediately
        const svg = document.getElementById('tree-svg');
        if (svg) this.render(svg);

        // Fire callback to notify main UI controller
        if (this.onNodeSelectedCallback) {
            this.onNodeSelectedCallback(this.selectedNode);
        }
    };

    // Update style properties for specific nodes
    MyTreesViz.updateNodeStyle = function(nodeId, properties) {
        let style = this.nodeStyles.get(nodeId);
        if (!style) {
            style = { stroke: '#0f4c64', strokeWidth: 2, strokeDasharray: 'none' };
        }
        this.nodeStyles.set(nodeId, { ...style, ...properties });

        const svg = document.getElementById('tree-svg');
        if (svg) this.render(svg);
    };

    // Apply a branch style to a whole clade (the node and all its descendants)
    MyTreesViz.applyStyleToClade = function(node, properties) {
        if (!node) return;
        const self = this;
        (function apply(n) {
            const base = self.nodeStyles.get(n.id) || { stroke: '#0f4c64', strokeWidth: 2, strokeDasharray: 'none' };
            self.nodeStyles.set(n.id, { ...base, ...properties });
            n.children.forEach(apply);
        })(node);

        const svg = document.getElementById('tree-svg');
        if (svg) this.render(svg);
    };

    // Apply FigTree publication preset
    MyTreesViz.applyFigTreePreset = function() {
        this.layout = 'rectangular-cladogram';
        this.alignTipLabels = true;
        this.showGuideLines = true;
        this.italicTaxa = true;
        this.cleanTaxaNames = true;
        this.showNodeDots = false;
        this.defaultBranchColor = '#111111';
        this.defaultBranchWidth = 1.8;
        this.rootStemLength = 35;
        this.labelsConfig.taxaFont = "'Times New Roman', Times, serif";
        this.labelsConfig.taxaSize = 13;
        this.labelsConfig.taxaColor = '#111111';
        this.labelsConfig.taxaWeight = 'normal';
        this.labelsConfig.bootstrapFont = "'Times New Roman', Times, serif";
        this.labelsConfig.bootstrapSize = 11;
        this.labelsConfig.bootstrapColor = '#111111';
        this.labelsConfig.bootstrapWeight = 'normal';
        this.nodeStyles.clear();
        const svg = document.getElementById('tree-svg');
        if (svg) this.render(svg);
    };

    // Register globally
    window.MyTreesViz = MyTreesViz;

})(window);
