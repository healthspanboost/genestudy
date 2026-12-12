"""Root-cause investigation: a recursive search over the biology behind a condition.
Design: docs/investigate-design.md."""
from .engine import Investigation
from .tree import Limits, Node, Tree

__all__ = ["Investigation", "Limits", "Node", "Tree"]
