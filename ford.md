---
project: fdot
summary: The graph layout of Graphviz dot, in modern Fortran
author: Jacob Williams
src_dir: ./src
output_dir: ./build/doc
project_github: https://github.com/jacobwilliams/fdot
display: public
         protected
source: true
graph: true
search: true
md_extensions: markdown.extensions.toc
---

A port of the part of Graphviz `dot` that [fdoc](https://github.com/jacobwilliams/fdoc) needs: give it
nodes and edges, and get an SVG drawing back as a string.

This is the API reference. The `README.md` in the repository shows how to use it.
