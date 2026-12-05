# Changelog

## 1.1.0 (2026-12-05)

- The four polyhedra turning about a vertical axis, at the top of the README (`docs/img/four_polyhedra.svg`,
  made by `tools/spin_svg.py`), and the authors and the results at the top of the README.

## 1.0.0 (2026-12-05)

- The four polyhedra Q, CF7, T7 and ON7, with integer coordinates (`polyhedra/`).
- `check.py`: checks exactly that a polyhedron is topologically convex and that every edge unfolding
  of it overlaps (Python standard library only).
- Tests, and the documents `docs/polyhedra.md`, `docs/verification.md` and `docs/format.md`.
- Animations of all edge unfoldings of the four polyhedra (`docs/img/`, made by `tools/unfoldings_svg.py`),
  with Markdown pages that show them one page at a time on GitHub (`docs/img/README.md`, made by
  `tools/unfoldings_md.py`) and an HTML page that does the same in a browser (`docs/unfoldings.html`).
