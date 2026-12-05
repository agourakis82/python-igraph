# The 24-cell in Python-igraph

The 24 vertices are the unit Hurwitz quaternions in four real coordinates. Eight are the signed coordinate vectors and sixteen have coordinates ±1/2. The script uses doubled integer coordinates to compute adjacency exactly. Each edge joins vertices one unit apart in 4D. Python-igraph stores the resulting graph and its quaternion coordinates. [John Baez, Two of My Favorite Numbers](https://math.ucr.edu/home/baez/8_and_24/8_and_24_web.pdf#page=16)

The script checks 24 vertices, 96 edges and degree 8 at every vertex. It also checks the incidence of the 24 octahedral cells by enumerating the supporting planes given by signed sums of two coordinates equal to 1.

For the Schlegel diagram, it projects from (0.9, 0.9, 0, 0) onto the plane w + x = 1, then expresses the plane in an orthonormal 3D frame. The six vertices on that plane form the outer octahedron shown in orange. The other 18 projected vertices lie inside it. The diagram preserves vertex and edge incidence. Lengths in the image depend on the projection and camera.

```sh
python -m pip install igraph==1.0.0 matplotlib==3.10.1
python cell24.py
```

The script writes 24-cell-schlegel.png next to the source. The example was prepared with assistance from Codex.
