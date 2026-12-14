"""Run with python3 tests/test_viscosity_filter_mpi.py (Open MPI and mpicc).

Exercise the production filter and full-sphere MPI routes on a 12-cap mesh.
Each result must match a serial reference and be bitwise independent of MPI
decomposition. Set MPICC or MPIEXEC to select a different Open MPI installation.
"""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


LIB = Path(__file__).resolve().parents[1] / "lib"

HARNESS = r"""
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "Full_parallel_related.c"

void parallel_process_termination(void) { MPI_Abort(MPI_COMM_WORLD, 1); }
void myerror(struct All_variables *E, char *msg) {
    fprintf(stderr, "%s\n", msg);
    MPI_Abort(E->parallel.world, 2);
}

/* FILTER */

enum { N = 4, NZ = 8 };
static struct All_variables state;

static void setup(struct All_variables *E, int horizontal, int radial) {
    E->parallel.world = MPI_COMM_WORLD;
    MPI_Comm_rank(E->parallel.world, &E->parallel.me);
    MPI_Comm_size(E->parallel.world, &E->parallel.nproc);
    E->parallel.nprocx = E->parallel.nprocy = horizontal;
    E->parallel.nprocz = radial;
    E->sphere.caps = 12;
    E->sphere.max_connections = 6; /* processor setup raises this to 8 for split caps */
    E->mesh.nsd = 3;
    E->mesh.levmin = E->mesh.levmax = E->mesh.gridmin = E->mesh.gridmax = 1;
    E->mesh.elx = E->mesh.ely = N;
    E->mesh.elz = NZ;
    E->mesh.noz = NZ + 1;
    full_parallel_processor_setup(E);
    full_parallel_domain_decomp0(E);

    int n = E->lmesh.nno + 1;
    E->node[1] = E->NODE[1][1] = calloc(n, sizeof *E->node[1]);
    E->ID[1][1] = calloc(n, sizeof *E->ID[1][1]);
    E->parallel.NODE[1][1] = calloc(n, sizeof *E->parallel.NODE[1][1]);
    E->parallel.EXCHANGE_NODE[1][1] = calloc(n, sizeof *E->parallel.EXCHANGE_NODE[1][1]);
    E->parallel.EXCHANGE_ID[1][1] = calloc(3*n, sizeof *E->parallel.EXCHANGE_ID[1][1]);
    full_parallel_domain_boundary_nodes(E);
    full_parallel_communication_routs_v(E);

    E->sx[1][3] = calloc(n, sizeof *E->sx[1][3]);
    E->ien[1] = calloc(E->lmesh.nel+1, sizeof *E->ien[1]);
    int e = 0, nz = E->lmesh.noz, nx = E->lmesh.nox;
    for (int y = 0; y < E->lmesh.ely; ++y)
        for (int x = 0; x < E->lmesh.elx; ++x)
            for (int z = 0; z < E->lmesh.elz; ++z) {
                ++e;
                for (int a = 1; a <= 8; ++a) {
                    const int *d = offset[a].vector;
                    E->ien[1][e].node[a] = 1+z+d[0]+nz*(x+d[1]+nx*(y+d[2]));
                }
            }
}

/* Global indices, independent of partitioning. Nonlinear tags distinguish
 * cap, tangent, depth and Gauss point, even in a sum of opposite faces. */
static float initial(int kind, int c, int x, int y, int z, int g) {
    if (kind == 0) return 7;
    if (kind == 1) return 1+z*z;
    unsigned i = ((((c*N+x)*N+y)*NZ+z)*8+g);
    return 1 + (i*i+73*i) % 997;
}

/* Follow the global cap graph, independent of PROCESSOR and MPI face packing.
 * Across an x/y join, tangent coordinates agree and the normal reverses.
 * Use local corner coordinates to locate the matching Gauss point. */
static float side(int kind, int c, int x, int y, int z, int g, int face) {
    int u = face <= 2 ? x : y, t = face <= 2 ? y : x;
    u += face % 2 ? -1 : 1;
    if (u < 0 || u >= N) {
        int other = cap_connections[c][face], back = 1;
        while (back <= 4 && cap_connections[other][back] != c) ++back;
        if (back > 4) parallel_process_termination();
        if ((face <= 2) != (back <= 2)) {
            const int *d = offset[g+1].vector;
            int gx = face <= 2 ? d[2] : 1-d[2];
            int gy = face <= 2 ? 1-d[1] : d[1];
            g = 4*d[0] + (gy ? 3-gx : gx);
        }
        c = other;
        face = back;
        u = face % 2 ? 0 : N-1;
    }
    return initial(kind, c, face <= 2 ? u : t, face <= 2 ? t : u, z, g);
}

static float reference(int kind, int c, int x, int y, int z, int g) {
    float v = initial(kind,c,x,y,z,g);
    /* Layer 2 straddles the cut. Its midpoint is .9356, .93565 or .9357. */
    if (z < (kind == 3 ? 2 : 3)) return v;
    double sum = initial(kind,c,x,y,z-1,g) + initial(kind,c,x,y,z == NZ-1 ? z : z+1,g);
    for (int face = 1; face <= 4; ++face)
        sum += side(kind,c,x,y,z,g,face);
    return (float)sqrt(v*(sum/6.));
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    struct All_variables *E = &state;
    setup(E, atoi(argv[1]), atoi(argv[2]));
    int rank = E->parallel.me, c = E->sphere.capid[1];
    FILE *out = rank ? NULL : fopen(argv[3], "wb");
    if (!rank && !out) myerror(E, "Cannot open output");
    float *eta[2] = {NULL, calloc(8*E->lmesh.nel+1, sizeof(float))};
    static float result[12][N][N][NZ][8];
    for (int kind = 0; kind < 4; ++kind) {
        double radius[NZ+1] = {.55,.90,.934,.9372,.945,.96,.975,.99,1.};
        if (kind == 1) radius[3] = 2*.93565-radius[2]; /* equality is excluded */
        if (kind == 3) radius[3] = .9374;
        for (int n = 1; n <= E->lmesh.nno; ++n)
            E->sx[1][3][n] = radius[E->lmesh.ezs + (n-1)%E->lmesh.noz];
        memset(result, 0, sizeof result);
        for (int pass = 0; pass < 2; ++pass) {
            if (pass) viscosity_filter(E, eta);
            int i = 0;
            for (int y = E->lmesh.eys; y < E->lmesh.eys+E->lmesh.ely; ++y)
            for (int x = E->lmesh.exs; x < E->lmesh.exs+E->lmesh.elx; ++x)
            for (int z = E->lmesh.ezs; z < E->lmesh.ezs+E->lmesh.elz; ++z)
            for (int g = 0; g < 8; ++g) {
                ++i;
                if (!pass) {
                    eta[1][i] = initial(kind,c,x,y,z,g);
                    continue;
                }
                float want = reference(kind,c,x,y,z,g), got = eta[1][i];
                if (want != got) {
                    fprintf(stderr, "case=%d cap=%d xyz=%d,%d,%d gp=%d expected %.9g got %.9g\n",
                            kind,c,x,y,z,g+1,want,got);
                    MPI_Abort(MPI_COMM_WORLD, 3);
                }
                result[c-1][x][y][z][g] = got;
            }
        }
        /* One owner per element. Reassemble in identical order on all runs. */
        MPI_Allreduce(MPI_IN_PLACE, result, sizeof result / sizeof(float),
                      MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
        if (!rank && fwrite(result, sizeof result, 1, out) != 1)
            myerror(E, "Cannot write output");
    }
    if (!rank) fclose(out);
    MPI_Finalize();
    return 0;
}
"""


def test_viscosity_filter_mpi():
    source = (LIB / "Viscosity_structures.c").read_text()
    begin = source.index("/* Extra shallow viscosity filter")
    end = source.index("static void record_tracer_visc(E,oldEEta)", begin)
    compiler = os.environ.get("MPICC", "mpicc")
    launcher = os.environ.get("MPIEXEC") or str(Path(shutil.which(compiler)).with_name("mpiexec"))
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "check.c").write_text(HARNESS.replace("/* FILTER */", source[begin:end]))
        subprocess.run([compiler, "-std=gnu99", "-O1", "-I", str(LIB), "check.c",
                        "-lm", "-o", "check"], cwd=work, check=True)
        baseline = None
        for xy, z in ((1, 1), (1, 2), (1, 4), (2, 1)):
            ranks = 12*xy*xy*z
            output = work / f"result-{xy}-{z}.bin"
            subprocess.run([launcher, "--oversubscribe", "-n", str(ranks), "./check",
                            str(xy), str(z), str(output)], cwd=work, check=True, timeout=90)
            values = output.read_bytes()
            assert len(values) == 4*12*4*4*8*8*4
            if baseline is None:
                baseline = values
            assert values == baseline, f"{xy}x{xy}x{z} differs from 12-rank result"
            print(f"PASS {ranks} ranks ({xy}x{xy}x{z} per cap), all four fields", flush=True)


if __name__ == "__main__":
    test_viscosity_filter_mpi()
