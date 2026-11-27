#!/usr/bin/env python3
"""Writes winding variants of the meshes used by tests/winding_tests.rs: for each source,
<name>_outward.obj (as given), _inward.obj (every face reversed), _mixed.obj (every second face
reversed), _unwelded.obj (one vertex list per face) and _rotated.obj (winding kept, each face starts
at its second vertex: a control for the f32 noise of a changed vertex order). Run from this directory: python3 make_copies.py
"""

from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / "examples/data"
SOURCES = {"hex": DATA / "hex.obj", "concave1": DATA / "concave1.obj",
           "cube_inside_ico": DATA / "cube_inside_ico.obj", "rough_plate": HERE / "rough_plate.obj"}


def read(path):
    verts, objects = [], []
    for line in path.read_text().splitlines():
        if line.startswith("v "):
            verts.append(line.split()[1:4])
        elif line.startswith("o "):
            objects.append((line.split(maxsplit=1)[1], []))
        elif line.startswith("f "):
            if not objects:
                objects.append(("shape", []))
            objects[-1][1].append([int(t.split("/")[0]) - 1 for t in line.split()[1:]])
    return verts, objects


def write(path, verts, objects, flip, unweld=False, rotate=False):
    lines, out_verts = [], [] if unweld else list(verts)
    for name, faces in objects:
        lines.append(f"o {name}")
        for k, face in enumerate(faces):
            face = face[::-1] if flip(k) else face
            face = face[1:] + face[:1] if rotate else face
            if unweld:
                start = len(out_verts)
                out_verts += [verts[i] for i in face]
                face = list(range(start, start + len(face)))
            lines.append("f " + " ".join(str(i + 1) for i in face))
    path.write_text("\n".join(f"v {' '.join(v)}" for v in out_verts) + "\n" + "\n".join(lines) + "\n")


if __name__ == "__main__":
    for name, src in SOURCES.items():
        verts, objects = read(src)
        write(HERE / f"{name}_outward.obj", verts, objects, lambda k: False)
        write(HERE / f"{name}_inward.obj", verts, objects, lambda k: True)
        write(HERE / f"{name}_mixed.obj", verts, objects, lambda k: k % 2 == 1)
        write(HERE / f"{name}_unwelded.obj", verts, objects, lambda k: False, unweld=True)
        write(HERE / f"{name}_rotated.obj", verts, objects, lambda k: False, rotate=True)
