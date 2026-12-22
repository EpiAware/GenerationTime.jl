# Standard EpiAware docstring conventions. DocStringExtensions `@template`
# blocks give every function, type, and the module a consistent docstring
# layout: a signature header, the authored prose, and — for types — an
# auto-generated field list.
#
# PACKAGE-OWNED: scaffold writes this once and never overwrites it.

@template (FUNCTIONS, METHODS, MACROS) = """
$(TYPEDSIGNATURES)
$(DOCSTRING)
"""

@template TYPES = """
$(TYPEDEF)
$(DOCSTRING)

---
## Fields
$(TYPEDFIELDS)
"""

@template MODULES = """
$(DOCSTRING)

---
## Exports
$(EXPORTS)
---
## Imports
$(IMPORTS)
"""
