import csv
import hashlib
from functools import cached_property
from io import StringIO

import numpy as np

from nwkit._kernels import ancestors as _ancestors
from nwkit._kernels import dense_names

CLADE_ID_PREFIX = "clade-sha256:"


def names_from_mask(mask, leaf_names):
    remaining = int(mask)
    length = remaining.bit_length()
    if remaining >= 0 and length >= 64 and 32 * remaining.bit_count() >= length:
        return dense_names(remaining.to_bytes((length + 7) // 8, "little"), leaf_names)
    names = []
    offset = 0
    while remaining:
        step = (remaining & -remaining).bit_length()
        offset += step
        names.append(leaf_names[offset - 1])
        remaining >>= step
    return names


class CladeIndex:
    """Compact descendant-tip index with child-order-independent clade IDs."""

    def __init__(self, tree):
        self.names = tuple(sorted(str(leaf.name) for leaf in tree.leaves()))
        self._all_names_mask = (1 << len(self.names)) - 1
        bit_by_name = {name: 1 << index for index, name in enumerate(self.names)}
        self.mask_by_node = dict()
        for node in tree.traverse(strategy="postorder"):
            if node.is_leaf:
                self.mask_by_node[node] = bit_by_name[str(node.name)]
            else:
                mask = 0
                for child in node.children:
                    mask |= self.mask_by_node[child]
                self.mask_by_node[node] = mask
        self._clade_id_by_node = dict()

    def names_for_mask(self, mask):
        remaining = int(mask) & self._all_names_mask
        return tuple(names_from_mask(remaining, self.names))

    def names_for_node(self, node):
        return self.names_for_mask(self.mask_by_node[node])

    @cached_property
    def _plain_csv_names(self):
        return all(
            name
            and "," not in name
            and '"' not in name
            and "\n" not in name
            and "\r" not in name
            for name in self.names
        )

    def csv_for_mask(self, mask):
        if self._plain_csv_names:
            return ",".join(
                names_from_mask(int(mask) & self._all_names_mask, self.names)
            )
        output = StringIO()
        csv.writer(output, lineterminator="").writerow(self.names_for_mask(mask))
        return output.getvalue()

    def csv_for_node(self, node):
        return self.csv_for_mask(self.mask_by_node[node])

    def count_for_mask(self, mask):
        return int(mask).bit_count()

    def count_for_node(self, node):
        return self.count_for_mask(self.mask_by_node[node])

    @cached_property
    def _hash_records(self):
        # Every ancestor hashes the same length-prefixed UTF-8 tip records.
        records = []
        for name in self.names:
            encoded = name.encode("utf-8")
            records.append(len(encoded).to_bytes(8, byteorder="big") + encoded)
        return tuple(records)

    def clade_id_for_node(self, node):
        if node not in self._clade_id_by_node:
            digest = hashlib.sha256(b"nwkit-clade-v1\0")
            mask = self.mask_by_node[node]
            for record in names_from_mask(mask, self._hash_records):
                digest.update(record)
            self._clade_id_by_node[node] = CLADE_ID_PREFIX + digest.hexdigest()
        return self._clade_id_by_node[node]


def preorder_lca_table(parents):
    """Index the minimum parent in each power-of-two preorder interval."""
    count = len(parents)
    minima = np.empty((count.bit_length(), count), dtype=np.intp)
    minima[0] = parents
    levels = bytearray(count)
    for level in range(1, len(minima)):
        half = 1 << (level - 1)
        width = count - 2 * half + 1
        previous = minima[level - 1]
        np.minimum(
            previous[:width], previous[half : half + width], out=minima[level, :width]
        )
        start = 2 * half
        end = min(2 * start, count)
        levels[start:end] = bytes([level]) * (end - start)
    return minima, bytes(levels)


class LcaIndex:
    """Use binary lifting for scalar queries and range minima for dense batches."""

    def __init__(self, tree):
        self.nodes = tuple(tree.traverse(strategy="preorder"))
        self.index_by_node = {node: index for index, node in enumerate(self.nodes)}
        parent = list()
        depth = list()
        for node in self.nodes:
            if node is tree:
                parent.append(self.index_by_node[node])
                depth.append(0)
            else:
                parent.append(self.index_by_node[node.up])
                depth.append(depth[self.index_by_node[node.up]] + 1)
        self.depth = depth
        self.parent = parent

    @cached_property
    def ancestors(self):
        # Dense covariance queries only need the direct parents.
        ancestors = [self.parent]
        max_levels = max(1, max(self.depth, default=0).bit_length())
        for _ in range(1, max_levels):
            previous = ancestors[-1]
            ancestors.append([previous[value] for value in previous])
        return ancestors

    def common_ancestor(self, node1, node2):
        index1 = self.index_by_node[node1]
        index2 = self.index_by_node[node2]
        return self.nodes[self.common_ancestor_indices(index1, index2)]

    def common_ancestor_indices(self, index1, index2):
        """Return the LCA index for two indices already resolved by this index."""

        if self.depth[index1] < self.depth[index2]:
            index1, index2 = index2, index1
        depth_difference = self.depth[index1] - self.depth[index2]
        while depth_difference:
            level = depth_difference.bit_length() - 1
            index1 = self.ancestors[level][index1]
            depth_difference ^= 1 << level
        if index1 == index2:
            return index1
        for ancestors in reversed(self.ancestors):
            if ancestors[index1] != ancestors[index2]:
                index1 = ancestors[index1]
                index2 = ancestors[index2]
        return self.ancestors[0][index1]

    def indexed_ancestors(self):
        """Return a vectorized lookup for pairs of node indices."""

        minima, levels = preorder_lca_table(self.parent)

        def lookup(first, second):
            left, right, output = _pair_buffers(first, second, np.intp)
            _ancestors(minima, levels, left, right, output.reshape(left.shape))
            return output

        return lookup


def _pair_buffers(first, second, dtype):
    """Expose broadcast node pairs as strided matrices without expanding grids."""
    left, right = np.broadcast_arrays(first, second)
    if left.dtype.kind not in "iu" or right.dtype.kind not in "iu":
        raise IndexError("Node indices must be integers.")
    output = np.empty(left.shape, dtype=dtype)
    shape = left.shape if left.ndim == 2 else (left.size, 1)
    return (
        np.asarray(left, dtype=np.intp).reshape(shape),
        np.asarray(right, dtype=np.intp).reshape(shape),
        output,
    )
