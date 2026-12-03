"""LLM agent: answers questions about the user's genome using local tools.

Privacy boundary: the LLM never sees the raw genome file or database. It can
only call the tools in `tools.py`, which run locally and return a few compact
rows. Those rows (plus the user's question) are all that leave the machine.
"""
