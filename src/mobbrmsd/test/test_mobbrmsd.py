import numpy
import pytest
import networkx
from mobbrmsd.dataclass import molecules, molecular_system, _sort_species_by_variance
from mobbrmsd.mobbrmsd import mobbrmsd, _auto_use_so3
from mobbrmsd.demo._coord_generator import coord_generator

# ---------------------------------------------------------------------------
# Molecule definitions used across symmetry and dispatch tests
# ---------------------------------------------------------------------------

# Water H2O: atom order O(0), H1(1), H2(2).  H1 and H2 interchangeable (C2 axis).
# No mirror symmetry included per test design.
WATER_SYM = [[0, 2, 1]]

# Hydrogen cyanide HCN: H(0), C(1), N(2).  All atoms distinct; no permutation symmetry.
HCN_SYM = None

# Methane CH4: C(0), H1(1), H2(2), H3(3), H4(4).
# Rotational symmetry group A4 (12 elements, 11 non-identity proper rotations).
# Mirror symmetry excluded per test design.
METHANE_SYM = [
    [0, 1, 3, 4, 2],  # (H2 H3 H4)
    [0, 1, 4, 2, 3],  # (H2 H4 H3)
    [0, 2, 1, 4, 3],  # (H1 H2)(H3 H4)
    [0, 2, 3, 1, 4],  # (H1 H2 H3)
    [0, 2, 4, 3, 1],  # (H1 H2 H4)
    [0, 3, 1, 2, 4],  # (H1 H3 H2)
    [0, 3, 2, 4, 1],  # (H1 H3 H4)
    [0, 3, 4, 1, 2],  # (H1 H3)(H2 H4)
    [0, 4, 1, 3, 2],  # (H1 H4 H2)
    [0, 4, 2, 1, 3],  # (H1 H4 H3)
    [0, 4, 3, 2, 1],  # (H1 H4)(H2 H3)
]


def make_cogen(d=3, seed=42):
    cog = coord_generator(d=d)
    cog.rng = numpy.random.default_rng(seed)
    cog.sog.rng = numpy.random.default_rng(seed)
    return cog


class TestRun3D:
    """Single-pair 3D RMSD (corresponds to demo/bb.py)."""

    def test_terminates(self):
        cog = make_cogen()
        x, y = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4, sym=[[1, 0, 2]])
        ret = mobbrmsd(mols=mols).run(x, y)
        assert ret.is_finished()

    def test_rmsd_nonnegative(self):
        cog = make_cogen()
        x, y = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4)
        ret = mobbrmsd(mols=mols).run(x, y)
        assert ret.rmsd() >= 0.0

    def test_same_coords_zero_rmsd(self):
        cog = make_cogen()
        x, _ = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4)
        ret = mobbrmsd(mols=mols).run(x, x)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)

    def test_bounds_enclose_rmsd(self):
        cog = make_cogen()
        x, y = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4, sym=[[1, 0, 2]])
        ret = mobbrmsd(mols=mols).run(x, y)
        assert ret.lowerbound_as_rmsd() <= ret.rmsd() + 1e-9
        assert ret.rmsd() <= ret.upperbound_as_rmsd() + 1e-9

    def test_rmsd_matches_simple_interface(self):
        cog = make_cogen()
        x, y = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4)
        mrmsd = mobbrmsd(mols=mols)
        assert mrmsd.rmsd(x, y) == pytest.approx(mrmsd.run(x, y).rmsd(), rel=1e-6)

    def test_accepts_rank3_input(self):
        cog = make_cogen()
        x, y = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4)
        mrmsd = mobbrmsd(mols=mols)
        ret_r2 = mrmsd.run(x, y)
        ret_r3 = mrmsd.run(x[numpy.newaxis], y[numpy.newaxis])
        assert ret_r2.rmsd() == pytest.approx(ret_r3.rmsd(), rel=1e-9)

    def test_multiframe_input_raises(self):
        cog = make_cogen()
        n_apm, n_mol = 3, 4
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(3)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        with pytest.raises(ValueError):
            mobbrmsd(mols=mols).run(xs, xs)


class TestRun2D:
    """Single-pair 2D RMSD (corresponds to demo/bb_2d.py)."""

    def test_terminates(self):
        cog = make_cogen(d=2)
        x, y = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4, sym=[[1, 0, 2]])
        ret = mobbrmsd(d=2, mols=mols).run(x, y)
        assert ret.is_finished()

    def test_same_coords_zero_rmsd(self):
        cog = make_cogen(d=2)
        x, _ = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4)
        ret = mobbrmsd(d=2, mols=mols).run(x, x)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)


class TestRunMultiComponent:
    """Multi-species molecular system (corresponds to demo/bb_multi.py)."""

    def test_terminates(self):
        cog = make_cogen()
        x, y = cog.generate_pair([2, 3], [3, 2], alpha=0.5, beta=1.0, remove_com=False)
        mols = molecular_system([
            molecules(n_apm=2, n_mol=3, sym=[[1, 0]]),
            molecules(n_apm=3, n_mol=2, sym=[[1, 0, 2]]),
        ])
        ret = mobbrmsd(mols=mols).run(x, y)
        assert ret.is_finished()

    def test_same_coords_zero_rmsd(self):
        cog = make_cogen()
        x, _ = cog.generate_pair([2, 3], [3, 2], alpha=0.5, beta=1.0, remove_com=False)
        mols = molecular_system([
            molecules(n_apm=2, n_mol=3),
            molecules(n_apm=3, n_mol=2),
        ])
        ret = mobbrmsd(mols=mols).run(x, x)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)


class TestBatchRun:
    """Batch RMSD computation (corresponds to demo/batch.py and batch_tri.py)."""

    def test_shape_ref_vs_target(self):
        cog = make_cogen()
        n_apm, n_mol, n_ref, n_tgt = 3, 4, 5, 8
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_ref)])
        ys = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_tgt)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        mat = mobbrmsd(mols=mols).batch_run(xs, ys)
        assert mat.shape == (n_tgt, n_ref)

    def test_ref_target_nonnegative(self):
        cog = make_cogen()
        n_apm, n_mol, n_ref, n_tgt = 3, 4, 5, 8
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_ref)])
        ys = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_tgt)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        mat = mobbrmsd(mols=mols).batch_run(xs, ys)
        assert numpy.all(mat >= 0)

    def test_triangular_shape(self):
        cog = make_cogen()
        n_apm, n_mol, n_str = 3, 4, 6
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_str)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        mat = mobbrmsd(mols=mols).batch_run(xs)
        assert mat.shape == (n_str, n_str)

    def test_triangular_symmetric(self):
        cog = make_cogen()
        n_apm, n_mol, n_str = 3, 4, 6
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_str)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        mat = mobbrmsd(mols=mols).batch_run(xs)
        numpy.testing.assert_allclose(mat, mat.T, atol=1e-9)

    def test_triangular_diagonal_zero(self):
        cog = make_cogen()
        n_apm, n_mol, n_str = 3, 4, 6
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_str)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        mat = mobbrmsd(mols=mols).batch_run(xs)
        numpy.testing.assert_allclose(numpy.diag(mat), 0.0, atol=1e-6)

    def test_triangular_nonnegative(self):
        cog = make_cogen()
        n_apm, n_mol, n_str = 3, 4, 6
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_str)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        mat = mobbrmsd(mols=mols).batch_run(xs)
        assert numpy.all(mat >= 0)


class TestMinSpanTree:
    """Minimum spanning tree (corresponds to demo/mst.py)."""

    def test_is_spanning_tree(self):
        cog = make_cogen()
        n_apm, n_mol, n_str = 3, 4, 8
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_str)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        g = mobbrmsd(mols=mols).min_span_tree(xs)
        assert isinstance(g, networkx.Graph)
        assert networkx.is_connected(g)
        assert g.number_of_nodes() == n_str
        assert g.number_of_edges() == n_str - 1

    def test_edge_weights_nonnegative(self):
        cog = make_cogen()
        n_apm, n_mol, n_str = 3, 4, 6
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_str)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        g = mobbrmsd(mols=mols).min_span_tree(xs)
        weights = networkx.get_edge_attributes(g, "weight").values()
        assert all(w >= 0 for w in weights)


class TestAtomOrder:
    """atom_order field and sorted_by_variance on molecular_system."""

    def _make_two_species_coords(self, seed=0):
        """Two species: 3-atom x 4-mol (species A) and 2-atom x 3-mol (species B).
        Returns coords [natom, 3] in A-then-B order and the split molecular_system."""
        rng = numpy.random.default_rng(seed)
        n_apm_a, n_mol_a = 3, 4
        n_apm_b, n_mol_b = 2, 3
        natom = n_apm_a * n_mol_a + n_apm_b * n_mol_b
        coords = rng.random((natom, 3))
        mols_a = molecules(n_apm=n_apm_a, n_mol=n_mol_a, name="A")
        mols_b = molecules(n_apm=n_apm_b, n_mol=n_mol_b, name="B")
        ms = molecular_system([mols_a, mols_b])
        return coords, ms, n_apm_a, n_mol_a, n_apm_b, n_mol_b

    def test_no_atom_order_runs(self):
        """molecular_system without atom_order works as before."""
        cog = make_cogen()
        x, y = cog.generate_pair([3, 2], [4, 3], alpha=0.5, beta=1.0, remove_com=False)
        ms = molecular_system([molecules(n_apm=3, n_mol=4), molecules(n_apm=2, n_mol=3)])
        ret = mobbrmsd(mols=ms).run(x, y)
        assert ret.is_finished()

    def test_identity_atom_order_same_result(self):
        """atom_order = identity permutation gives same RMSD as no atom_order."""
        cog = make_cogen()
        x, y = cog.generate_pair(3, 4, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=4)
        natom = 3 * 4
        identity = numpy.arange(natom)
        ms_plain = molecular_system([mols])
        ms_ordered = molecular_system([mols], atom_order=identity)
        ret_plain = mobbrmsd(mols=ms_plain).run(x, y)
        ret_ordered = mobbrmsd(mols=ms_ordered).run(x, y)
        assert ret_plain.rmsd() == pytest.approx(ret_ordered.rmsd(), rel=1e-9)

    def test_atom_order_permuted_coords_same_result(self):
        """Permuting coords with atom_order inverse gives same RMSD as plain."""
        rng = numpy.random.default_rng(7)
        n_apm, n_mol = 3, 4
        natom = n_apm * n_mol
        x = rng.random((natom, 3))
        y = rng.random((natom, 3))

        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        rmsd_plain = mobbrmsd(mols=mols).run(x, y).rmsd()

        # Shuffle atom order and tell molecular_system about it
        perm = rng.permutation(natom)
        inv_perm = numpy.argsort(perm)
        ms = molecular_system([mols], atom_order=perm)
        # Supply coords in shuffled order; atom_order undoes the shuffle
        rmsd_ordered = mobbrmsd(mols=ms).run(x[inv_perm], y[inv_perm]).rmsd()
        assert rmsd_plain == pytest.approx(rmsd_ordered, rel=1e-6)

    def test_sorted_by_variance_is_valid_permutation(self):
        """sorted_by_variance returns valid atom_order covering all atoms."""
        coords, ms, n_apm_a, n_mol_a, n_apm_b, n_mol_b = self._make_two_species_coords()
        ms2 = ms.sorted_by_variance(coords)
        natom = n_apm_a * n_mol_a + n_apm_b * n_mol_b
        assert ms2.atom_order is not None
        assert sorted(ms2.atom_order.tolist()) == list(range(natom))

    def test_sorted_by_variance_same_rmsd(self):
        """sorted_by_variance does not change the RMSD result."""
        rng = numpy.random.default_rng(13)
        n_apm_a, n_mol_a = 3, 4
        n_apm_b, n_mol_b = 2, 3
        natom = n_apm_a * n_mol_a + n_apm_b * n_mol_b
        x = rng.random((natom, 3))
        y = rng.random((natom, 3))

        ms = molecular_system([
            molecules(n_apm=n_apm_a, n_mol=n_mol_a),
            molecules(n_apm=n_apm_b, n_mol=n_mol_b),
        ])
        ms_sorted = ms.sorted_by_variance(x)

        rmsd_plain = mobbrmsd(mols=ms).run(x, y).rmsd()
        rmsd_sorted = mobbrmsd(mols=ms_sorted).run(x[ms_sorted.atom_order], y[ms_sorted.atom_order]).rmsd()
        assert rmsd_plain == pytest.approx(rmsd_sorted, rel=1e-6)

    def test_sort_species_by_variance_ordering(self):
        """_sort_species_by_variance puts higher-variance species first."""
        rng = numpy.random.default_rng(99)
        # Species A: very spread out; species B: very compact
        n_apm, n_mol = 1, 6
        coords_a = rng.random((n_mol, 3)) * 100.0   # large spread
        coords_b = rng.random((n_mol, 3)) * 0.01    # tiny spread
        coords = numpy.vstack([coords_a, coords_b])

        mols_a = molecules(n_apm=n_apm, n_mol=n_mol, name="A")
        mols_b = molecules(n_apm=n_apm, n_mol=n_mol, name="B")
        atom_order = numpy.arange(2 * n_mol)

        new_mols, new_order = _sort_species_by_variance([mols_a, mols_b], atom_order, coords)
        # Species A (high variance) should come first
        assert new_mols[0].name == "A"
        assert new_mols[1].name == "B"


class TestFromMDTraj:
    """molecular_system.from_mdtraj topology auto-detection."""

    @pytest.fixture
    def simple_topology(self):
        """3 water (3 atoms each) + 2 methanol (6 atoms each)."""
        mdtraj = pytest.importorskip("mdtraj")
        top = mdtraj.Topology()
        chain = top.add_chain()
        for _ in range(3):
            res = top.add_residue("WAT", chain)
            for elem_sym in ("O", "H", "H"):
                top.add_atom(elem_sym, mdtraj.element.Element.getBySymbol(elem_sym), res)
        for _ in range(2):
            res = top.add_residue("MOL", chain)
            for elem_sym in ("C", "O", "H", "H", "H", "H"):
                top.add_atom(elem_sym, mdtraj.element.Element.getBySymbol(elem_sym), res)
        return top

    def test_species_count(self, simple_topology):
        ms = molecular_system.from_mdtraj(simple_topology)
        assert len(ms.mols) == 2

    def test_n_mol_correct(self, simple_topology):
        ms = molecular_system.from_mdtraj(simple_topology)
        by_name = {m.name: m for m in ms.mols}
        assert by_name["WAT"].n_mol == 3
        assert by_name["MOL"].n_mol == 2

    def test_n_apm_correct(self, simple_topology):
        ms = molecular_system.from_mdtraj(simple_topology)
        by_name = {m.name: m for m in ms.mols}
        assert by_name["WAT"].n_apm == 3
        assert by_name["MOL"].n_apm == 6

    def test_atom_order_is_valid_permutation(self, simple_topology):
        ms = molecular_system.from_mdtraj(simple_topology)
        natom = 3 * 3 + 2 * 6
        assert ms.atom_order is not None
        assert sorted(ms.atom_order.tolist()) == list(range(natom))

    def test_rmsd_with_atom_order_zero_on_self(self, simple_topology):
        ms = molecular_system.from_mdtraj(simple_topology)
        natom = 3 * 3 + 2 * 6
        rng = numpy.random.default_rng(0)
        coords = rng.random((natom, 3))
        # Pass coords in original (topology) order; atom_order remaps them
        ret = mobbrmsd(mols=ms).run(coords, coords)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)

    def test_sort_by_variance_with_coords(self, simple_topology):
        mdtraj = pytest.importorskip("mdtraj")
        natom = 3 * 3 + 2 * 6
        rng = numpy.random.default_rng(5)
        coords = rng.random((natom, 3))
        ms = molecular_system.from_mdtraj(simple_topology, coords=coords)
        # Species order may differ but atom_order must still be a valid permutation
        assert sorted(ms.atom_order.tolist()) == list(range(natom))


class TestBuildJsonRoundtrip:
    """TopologyBuilder → build() → molecular_system.to_dict() → parse.load() round-trip.

    Verifies that the JSON produced by ``command_build`` (via ``mols.to_dict()``)
    can be consumed by ``run -i`` (via ``parse.load()``).
    """

    def test_to_dict_has_molecular_system_key(self):
        from mobbrmsd.run.topology_builder import TopologyBuilder

        mols = TopologyBuilder().add(n_apm=2, n_mol=3).build()
        d = mols.to_dict()
        assert "molecular_system" in d
        assert "molecules" in d["molecular_system"]

    def test_simple_roundtrip(self):
        from mobbrmsd.run.topology_builder import TopologyBuilder
        from mobbrmsd.run.parse import load

        mols = TopologyBuilder().add(n_apm=3, n_mol=4, name="Water").build()
        loaded = load(mols.to_dict())
        assert loaded is not None
        assert len(loaded.mols) == 1
        assert loaded.mols[0].n_apm == 3
        assert loaded.mols[0].n_mol == 4
        assert loaded.mols[0].name == "Water"

    def test_sym_preserved(self):
        from mobbrmsd.run.topology_builder import TopologyBuilder
        from mobbrmsd.run.parse import load

        mols = TopologyBuilder().add(n_apm=3, n_mol=4, sym=[[1, 0, 2]]).build()
        loaded = load(mols.to_dict())
        assert loaded is not None
        assert loaded.mols[0].sym == [[1, 0, 2]]

    def test_multispecies_roundtrip(self):
        from mobbrmsd.run.topology_builder import TopologyBuilder
        from mobbrmsd.run.parse import load

        mols = (
            TopologyBuilder()
            .add(n_apm=3, n_mol=4, name="Water")
            .add(n_apm=6, n_mol=2, name="Methanol")
            .build()
        )
        loaded = load(mols.to_dict())
        assert loaded is not None
        assert len(loaded.mols) == 2
        by_name = {m.name: m for m in loaded.mols}
        assert by_name["Water"].n_apm == 3
        assert by_name["Water"].n_mol == 4
        assert by_name["Methanol"].n_apm == 6
        assert by_name["Methanol"].n_mol == 2

    def test_json_file_roundtrip(self, tmp_path):
        import json
        from mobbrmsd.run.topology_builder import TopologyBuilder
        from mobbrmsd.run.parse import load

        mols = TopologyBuilder().add(n_apm=3, n_mol=4, sym=[[1, 0, 2]], name="Water").build()
        out = tmp_path / "topology.json"
        out.write_text(json.dumps(mols.to_dict(), indent=2))
        loaded = load(json.loads(out.read_text()))
        assert loaded is not None
        assert loaded.mols[0].n_apm == 3
        assert loaded.mols[0].n_mol == 4
        assert loaded.mols[0].sym == [[1, 0, 2]]

    def test_atom_names_not_in_output(self):
        """atom_names are builder-only and must not appear in molecular_system JSON."""
        from mobbrmsd.run.topology_builder import TopologyBuilder

        mols = (
            TopologyBuilder()
            .add(n_apm=3, n_mol=4, atom_names=["OW", "HW1", "HW2"])
            .build()
        )
        d = mols.to_dict()
        for mol_entry in d["molecular_system"]["molecules"]:
            assert "atom_names" not in mol_entry

    def test_loaded_system_runs(self):
        """A molecular_system loaded from build JSON can run mobbrmsd without error."""
        from mobbrmsd.run.topology_builder import TopologyBuilder
        from mobbrmsd.run.parse import load

        mols = TopologyBuilder().add(n_apm=3, n_mol=4, sym=[[1, 0, 2]]).build()
        loaded = load(mols.to_dict())

        rng = numpy.random.default_rng(0)
        natom = 3 * 4
        x = rng.random((natom, 3))
        y = rng.random((natom, 3))
        ret = mobbrmsd(mols=loaded).run(x, y)
        assert ret.is_finished()
        assert ret.rmsd() >= 0.0


# ---------------------------------------------------------------------------
# TestRunMaxeval — partial evaluation and restart
# (derived from vpaa/iterate.py in mobbrmsd_testcodes)
# ---------------------------------------------------------------------------

class TestRunMaxeval:
    """Partial evaluation via maxeval and resume via result.restart()."""

    @pytest.fixture
    def mrmsd_pair(self):
        """n_mol=5 gives a large-enough search tree that maxeval=1 rarely finishes."""
        cog = make_cogen(seed=7)
        x, y = cog.generate_pair(3, 5, alpha=0.5, beta=1.0)
        mols = molecules(n_apm=3, n_mol=5)
        return mobbrmsd(mols=mols), x, y

    def test_maxeval_1_bounds_valid(self, mrmsd_pair):
        mrmsd, x, y = mrmsd_pair
        ret = mrmsd.run(x, y, maxeval=1)
        assert ret.lowerbound_as_rmsd() <= ret.upperbound_as_rmsd() + 1e-9

    def test_maxeval_1_n_eval_less_than_full(self, mrmsd_pair):
        """Partial run evaluates fewer nodes than a full run."""
        mrmsd, x, y = mrmsd_pair
        n_full = mrmsd.run(x, y).n_eval()
        n_partial = mrmsd.run(x, y, maxeval=1).n_eval()
        assert n_partial <= n_full

    def test_restart_eventually_finishes(self, mrmsd_pair):
        mrmsd, x, y = mrmsd_pair
        ret = mrmsd.run(x, y, maxeval=1)
        ret.restart()
        assert ret.is_finished()

    def test_restart_rmsd_matches_full_run(self, mrmsd_pair):
        mrmsd, x, y = mrmsd_pair
        rmsd_full = mrmsd.run(x, y).rmsd()
        ret = mrmsd.run(x, y, maxeval=1)
        ret.restart()
        assert ret.rmsd() == pytest.approx(rmsd_full, rel=1e-6)

    def test_bounds_tighten_after_restart(self, mrmsd_pair):
        """Upper bound after restart ≤ upper bound from partial run."""
        mrmsd, x, y = mrmsd_pair
        ret_partial = mrmsd.run(x, y, maxeval=1)
        ub_partial = ret_partial.upperbound_as_rmsd()
        ret_partial.restart()
        assert ret_partial.upperbound_as_rmsd() <= ub_partial + 1e-9

    def test_same_coords_restart_zero_rmsd(self):
        """Partial run then restart on identical coords gives RMSD ≈ 0."""
        cog = make_cogen(seed=99)
        x, _ = cog.generate_pair(3, 5, alpha=0.5, beta=1.0)
        mols = molecules(n_apm=3, n_mol=5)
        mrmsd = mobbrmsd(mols=mols)
        ret = mrmsd.run(x, x, maxeval=1)
        ret.restart()
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)


# ---------------------------------------------------------------------------
# TestRunCutoff — early termination via cutoff / ub_cutoff
# (derived from vpaa/timing.py in mobbrmsd_testcodes)
# ---------------------------------------------------------------------------

class TestRunCutoff:
    """Early termination controlled by cutoff and ub_cutoff thresholds."""

    @pytest.fixture
    def mrmsd_pair(self):
        cog = make_cogen(seed=13)
        x, y = cog.generate_pair(3, 5, alpha=0.8, beta=1.0)
        mols = molecules(n_apm=3, n_mol=5)
        return mobbrmsd(mols=mols), x, y

    def test_high_cutoff_always_finishes(self, mrmsd_pair):
        """A very large cutoff never triggers early termination."""
        mrmsd, x, y = mrmsd_pair
        ret = mrmsd.run(x, y, cutoff=1000.0)
        assert ret.is_finished()

    def test_cutoff_result_bounds_valid(self, mrmsd_pair):
        """Even with cutoff=0, the bounds are still ordered correctly."""
        mrmsd, x, y = mrmsd_pair
        ret = mrmsd.run(x, y, cutoff=0.0)
        assert ret.lowerbound_as_rmsd() <= ret.upperbound_as_rmsd() + 1e-9

    def test_ub_cutoff_result_bounds_valid(self, mrmsd_pair):
        mrmsd, x, y = mrmsd_pair
        ret = mrmsd.run(x, y, ub_cutoff=0.0)
        assert ret.lowerbound_as_rmsd() <= ret.upperbound_as_rmsd() + 1e-9

    def test_cutoff_rmsd_is_nonneg(self, mrmsd_pair):
        mrmsd, x, y = mrmsd_pair
        ret = mrmsd.run(x, y, cutoff=0.0)
        assert ret.rmsd() >= 0.0

    def test_batch_run_with_cutoff_shape_preserved(self):
        """batch_run with cutoff still returns the correct matrix shape."""
        cog = make_cogen(seed=17)
        n_apm, n_mol, n_str = 3, 4, 5
        xs = numpy.array([cog.generate(n_apm, n_mol, 0.5, 1.0) for _ in range(n_str)])
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        mat = mobbrmsd(mols=mols).batch_run(xs, verbose=False, cutoff=1000.0)
        assert mat.shape == (n_str, n_str)
        assert numpy.all(mat >= 0)


# ---------------------------------------------------------------------------
# TestFromMDTrajWithSym — sym_template option on from_mdtraj
# (new feature added in this session; no equivalent in mobbrmsd_testcodes)
# ---------------------------------------------------------------------------

class TestFromMDTrajWithSym:
    """molecular_system.from_mdtraj with sym_template symmetry detection."""

    @pytest.fixture(scope="class")
    @classmethod
    def water_top_xyz(cls):
        """Single-residue water topology + Å coords (also used by test_sym_detect)."""
        mdtraj = pytest.importorskip("mdtraj")
        top = mdtraj.Topology()
        chain = top.add_chain()
        res = top.add_residue("WAT", chain)
        O  = top.add_atom("O",  mdtraj.element.oxygen,   res)
        H1 = top.add_atom("H1", mdtraj.element.hydrogen, res)
        H2 = top.add_atom("H2", mdtraj.element.hydrogen, res)
        top.add_bond(O, H1)
        top.add_bond(O, H2)
        angle = 104.5 * numpy.pi / 180
        xyz = numpy.array([
            [0.000, 0.000, 0.000],
            [0.960, 0.000, 0.000],
            [0.960 * numpy.cos(angle), 0.960 * numpy.sin(angle), 0.000],
        ])
        return top, xyz

    def test_no_sym_without_template(self, water_top_xyz):
        top, xyz = water_top_xyz
        ms = molecular_system.from_mdtraj(top, coords=xyz)
        for m in ms.mols:
            assert m.sym is None

    def test_sym_detected_with_template(self, water_top_xyz):
        top, xyz = water_top_xyz
        ms = molecular_system.from_mdtraj(top, coords=xyz, sym_template=xyz, sym_eps=0.05)
        by_name = {m.name: m for m in ms.mols}
        wat = by_name["WAT"]
        assert wat.sym is not None
        assert len(wat.sym) == 1   # H-swap only

    def test_sym_hswap_permutation_correct(self, water_top_xyz):
        top, xyz = water_top_xyz
        ms = molecular_system.from_mdtraj(top, coords=xyz, sym_template=xyz, sym_eps=0.05)
        wat = [m for m in ms.mols if m.name == "WAT"][0]
        assert wat.sym[0] == [0, 2, 1]   # O stays, H1 ↔ H2

    def test_sym_rmsd_self_zero(self, water_top_xyz):
        """RMSD(x, x) is zero regardless of sym setting."""
        top, xyz = water_top_xyz
        ms = molecular_system.from_mdtraj(top, coords=xyz, sym_template=xyz, sym_eps=0.05)
        ret = mobbrmsd(mols=ms).run(xyz, xyz)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)

    def test_sym_eps_nm_same_result(self, water_top_xyz):
        """sym_template in nm with the same eps gives identical sym detection."""
        top, xyz_ang = water_top_xyz
        xyz_nm = xyz_ang * 0.1
        ms_ang = molecular_system.from_mdtraj(top, coords=xyz_ang, sym_template=xyz_ang, sym_eps=0.05)
        ms_nm  = molecular_system.from_mdtraj(top, coords=xyz_nm,  sym_template=xyz_nm,  sym_eps=0.05)
        sym_ang = [m.sym for m in ms_ang.mols]
        sym_nm  = [m.sym for m in ms_nm.mols]
        assert sym_ang == sym_nm


class TestRunSO3:
    """SO3 B&B interface: use_so3=True, greedy={False,True}."""

    @pytest.fixture
    def setup(self):
        cog = make_cogen(d=3, seed=7)
        mols = molecules(n_apm=3, n_mol=3)
        ms = molecular_system(mols=[mols])
        x, y = cog.generate_pair(3, 3, alpha=0.8, beta=1.0)
        return ms, x, y

    def test_rmsd_nonnegative_ao(self, setup):
        ms, x, y = setup
        val = mobbrmsd(mols=ms, use_so3=True, greedy=False).rmsd(x, y)
        assert val >= 0.0

    def test_rmsd_nonnegative_greedy(self, setup):
        ms, x, y = setup
        val = mobbrmsd(mols=ms, use_so3=True, greedy=True).rmsd(x, y)
        assert val >= 0.0

    def test_ao_and_greedy_agree(self, setup):
        ms, x, y = setup
        ao = mobbrmsd(mols=ms, use_so3=True, greedy=False).rmsd(x, y)
        gr = mobbrmsd(mols=ms, use_so3=True, greedy=True).rmsd(x, y)
        assert abs(ao - gr) < 1e-9

    def test_run_returns_finished(self, setup):
        ms, x, y = setup
        ret = mobbrmsd(mols=ms, use_so3=True, greedy=False).run(x, y)
        assert ret.is_finished()

    def test_run_greedy_returns_finished(self, setup):
        ms, x, y = setup
        ret = mobbrmsd(mols=ms, use_so3=True, greedy=True).run(x, y)
        assert ret.is_finished()

    def test_same_coords_zero_rmsd(self, setup):
        ms, x, _ = setup
        val = mobbrmsd(mols=ms, use_so3=True).rmsd(x, x)
        assert val < 1e-6

    def test_batch_run_shape_ao(self, setup):
        ms, _, _ = setup
        rng = numpy.random.default_rng(99)
        Xs = rng.standard_normal((5, 9, 3))
        mat = mobbrmsd(mols=ms, use_so3=True, greedy=False).batch_run(Xs)
        assert mat.shape == (5, 5)
        assert numpy.all(mat >= 0)

    def test_batch_run_shape_greedy(self, setup):
        ms, _, _ = setup
        rng = numpy.random.default_rng(99)
        Xs = rng.standard_normal((5, 9, 3))
        mat = mobbrmsd(mols=ms, use_so3=True, greedy=True).batch_run(Xs)
        assert mat.shape == (5, 5)
        assert numpy.all(mat >= 0)

    def test_batch_run_xy_shape(self, setup):
        ms, _, _ = setup
        rng = numpy.random.default_rng(99)
        Xs = rng.standard_normal((4, 9, 3))
        Ys = rng.standard_normal((3, 9, 3))
        mat = mobbrmsd(mols=ms, use_so3=True).batch_run(Xs, Ys)
        assert mat.shape == (3, 4)


# ---------------------------------------------------------------------------
# TestSymmetry — intramolecular symmetry: water, HCN, methane
# ---------------------------------------------------------------------------

class TestSymmetry:
    """Correctness tests for molecular species with intramolecular symmetry.

    Three cases:
      * Water   H2O  (n_apm=3, C2 rotation only): sym = [[0, 2, 1]]
      * HCN           (n_apm=3, all atoms distinct): sym = None
      * Methane CH4   (n_apm=5, A4 proper rotations): 11 non-identity perms
    """

    # --- Water (H2O, C2 rotation, no mirror) ---

    def test_water_sym_terminates(self):
        rng = numpy.random.default_rng(10)
        mols = molecules(n_apm=3, n_mol=4, sym=WATER_SYM)
        x = rng.standard_normal((12, 3))
        y = rng.standard_normal((12, 3))
        ret = mobbrmsd(mols=mols, use_so3=False).run(x, y)
        assert ret.is_finished()

    def test_water_sym_rmsd_nonneg(self):
        rng = numpy.random.default_rng(11)
        mols = molecules(n_apm=3, n_mol=4, sym=WATER_SYM)
        x = rng.standard_normal((12, 3))
        y = rng.standard_normal((12, 3))
        assert mobbrmsd(mols=mols, use_so3=False).run(x, y).rmsd() >= 0.0

    def test_water_sym_self_zero(self):
        rng = numpy.random.default_rng(12)
        mols = molecules(n_apm=3, n_mol=4, sym=WATER_SYM)
        x = rng.standard_normal((12, 3))
        ret = mobbrmsd(mols=mols, use_so3=False).run(x, x)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)

    def test_water_sym_le_nosym(self):
        """With H-swap symmetry, mobbRMSD(x,y) <= mobbRMSD without symmetry."""
        rng = numpy.random.default_rng(13)
        x = rng.standard_normal((12, 3))
        y = rng.standard_normal((12, 3))
        rmsd_sym   = mobbrmsd(mols=molecules(n_apm=3, n_mol=4, sym=WATER_SYM),  use_so3=False).run(x, y).rmsd()
        rmsd_nosym = mobbrmsd(mols=molecules(n_apm=3, n_mol=4),                  use_so3=False).run(x, y).rmsd()
        assert rmsd_sym <= rmsd_nosym + 1e-9

    # --- HCN (no symmetry) ---

    def test_hcn_nosym_terminates(self):
        rng = numpy.random.default_rng(20)
        mols = molecules(n_apm=3, n_mol=5, sym=HCN_SYM)
        x = rng.standard_normal((15, 3))
        y = rng.standard_normal((15, 3))
        ret = mobbrmsd(mols=mols, use_so3=False).run(x, y)
        assert ret.is_finished()

    def test_hcn_nosym_self_zero(self):
        rng = numpy.random.default_rng(21)
        mols = molecules(n_apm=3, n_mol=5, sym=HCN_SYM)
        x = rng.standard_normal((15, 3))
        ret = mobbrmsd(mols=mols, use_so3=False).run(x, x)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)

    # --- Methane (CH4, A4 proper rotations, no mirror) ---

    def test_methane_a4sym_terminates(self):
        rng = numpy.random.default_rng(30)
        mols = molecules(n_apm=5, n_mol=3, sym=METHANE_SYM)
        x = rng.standard_normal((15, 3))
        y = rng.standard_normal((15, 3))
        ret = mobbrmsd(mols=mols, use_so3=False).run(x, y)
        assert ret.is_finished()

    def test_methane_a4sym_self_zero(self):
        rng = numpy.random.default_rng(31)
        mols = molecules(n_apm=5, n_mol=3, sym=METHANE_SYM)
        x = rng.standard_normal((15, 3))
        ret = mobbrmsd(mols=mols, use_so3=False).run(x, x)
        assert ret.rmsd() == pytest.approx(0.0, abs=1e-6)

    def test_methane_a4sym_le_nosym(self):
        """A4 symmetry gives RMSD <= no-symmetry result."""
        rng = numpy.random.default_rng(32)
        x = rng.standard_normal((15, 3))
        y = rng.standard_normal((15, 3))
        rmsd_sym   = mobbrmsd(mols=molecules(n_apm=5, n_mol=3, sym=METHANE_SYM), use_so3=False).run(x, y).rmsd()
        rmsd_nosym = mobbrmsd(mols=molecules(n_apm=5, n_mol=3),                   use_so3=False).run(x, y).rmsd()
        assert rmsd_sym <= rmsd_nosym + 1e-9

    def test_methane_a4sym_bounds_valid(self):
        rng = numpy.random.default_rng(33)
        mols = molecules(n_apm=5, n_mol=3, sym=METHANE_SYM)
        x = rng.standard_normal((15, 3))
        y = rng.standard_normal((15, 3))
        ret = mobbrmsd(mols=mols, use_so3=False).run(x, y)
        assert ret.lowerbound_as_rmsd() <= ret.rmsd() + 1e-9
        assert ret.rmsd() <= ret.upperbound_as_rmsd() + 1e-9


# ---------------------------------------------------------------------------
# TestAutoDispatch — _auto_use_so3 and use_so3="auto" behavior
# ---------------------------------------------------------------------------

class TestAutoDispatch:
    """Tests for the empirical auto-dispatch rule.

    _dispatch.json thresholds (n_apm_max -> n_mol crossover):
      n_apm >= 3 -> thr = 8
      n_apm >= 2 -> thr = 11
      n_apm >= 1 -> thr = 13

    Note: thresholds were measured on molecules WITHOUT intramolecular symmetry.
    With symmetry the crossover shifts (more molecules needed before SO3 wins),
    so the current rule is conservative (may use SO3 slightly early).
    """

    # --- _auto_use_so3 unit tests ---

    def _mols(self, n_apm, n_mol, sym=None):
        return [molecules(n_apm=n_apm, n_mol=n_mol, sym=sym)]

    def test_small_nmol_vanilla(self):
        assert _auto_use_so3(self._mols(1, 5)) is False

    def test_at_threshold_n_apm1(self):
        assert _auto_use_so3(self._mols(1, 13)) is True

    def test_below_threshold_n_apm1(self):
        assert _auto_use_so3(self._mols(1, 12)) is False

    def test_at_threshold_n_apm2(self):
        assert _auto_use_so3(self._mols(2, 11)) is True

    def test_below_threshold_n_apm2(self):
        assert _auto_use_so3(self._mols(2, 10)) is False

    def test_at_threshold_n_apm3(self):
        assert _auto_use_so3(self._mols(3, 10)) is True

    def test_below_threshold_n_apm3(self):
        assert _auto_use_so3(self._mols(3, 9)) is False

    def test_n_apm_max_governs_multispecies(self):
        """n_apm_max=3 picks the n_apm>=3 threshold (10) even if one species has n_apm=1."""
        mols_list = [molecules(n_apm=1, n_mol=2), molecules(n_apm=3, n_mol=10)]
        assert _auto_use_so3(mols_list) is True

    # --- Water with sym: dispatch by n_mol, sym does not affect threshold ---

    def test_water_small_auto_vanilla(self):
        mols = molecules(n_apm=3, n_mol=5, sym=WATER_SYM)
        mm = mobbrmsd(mols=mols)
        assert mm.use_so3 is False

    def test_water_large_auto_so3(self):
        mols = molecules(n_apm=3, n_mol=10, sym=WATER_SYM)
        mm = mobbrmsd(mols=mols)
        assert mm.use_so3 is True

    def test_water_explicit_override(self):
        mols = molecules(n_apm=3, n_mol=10, sym=WATER_SYM)
        assert mobbrmsd(mols=mols, use_so3=False).use_so3 is False
        assert mobbrmsd(mols=mols, use_so3=True).use_so3 is True

    # --- HCN (no sym): same thresholds as plain n_apm=3 ---

    def test_hcn_small_auto_vanilla(self):
        mols = molecules(n_apm=3, n_mol=5, sym=HCN_SYM)
        assert mobbrmsd(mols=mols).use_so3 is False

    def test_hcn_large_auto_so3(self):
        mols = molecules(n_apm=3, n_mol=10, sym=HCN_SYM)
        assert mobbrmsd(mols=mols).use_so3 is True

    # --- Methane (A4 sym, n_apm=5): n_apm_max=5 falls into n_apm>=5 -> thr=6 ---

    def test_methane_small_auto_vanilla(self):
        mols = molecules(n_apm=5, n_mol=5, sym=METHANE_SYM)
        assert mobbrmsd(mols=mols).use_so3 is False

    def test_methane_large_auto_so3(self):
        mols = molecules(n_apm=5, n_mol=8, sym=METHANE_SYM)
        assert mobbrmsd(mols=mols).use_so3 is True

    # --- Correctness: auto-dispatched run still returns valid RMSD ---

    def test_water_auto_run_valid(self):
        rng = numpy.random.default_rng(40)
        mols = molecules(n_apm=3, n_mol=4, sym=WATER_SYM)
        x = rng.standard_normal((12, 3))
        y = rng.standard_normal((12, 3))
        ret = mobbrmsd(mols=mols).run(x, y)
        assert ret.rmsd() >= 0.0
        assert ret.is_finished()

    def test_hcn_auto_run_valid(self):
        rng = numpy.random.default_rng(41)
        mols = molecules(n_apm=3, n_mol=4, sym=HCN_SYM)
        x = rng.standard_normal((12, 3))
        y = rng.standard_normal((12, 3))
        ret = mobbrmsd(mols=mols).run(x, y)
        assert ret.rmsd() >= 0.0
        assert ret.is_finished()

    def test_methane_auto_run_valid(self):
        rng = numpy.random.default_rng(42)
        mols = molecules(n_apm=5, n_mol=3, sym=METHANE_SYM)
        x = rng.standard_normal((15, 3))
        y = rng.standard_normal((15, 3))
        ret = mobbrmsd(mols=mols).run(x, y)
        assert ret.rmsd() >= 0.0
        assert ret.is_finished()


# ---------------------------------------------------------------------------
# TestSO3DFSLayout — verify mod_so3_dfs compile-time constants via Fortran
# ---------------------------------------------------------------------------

class TestSO3DFSLayout:
    """Unit tests for DFS stack layout constants exported from mod_so3_dfs.

    Expected values are computed from the design formulas:
      RFRAME = 4*MAX_CS + 16 + MAX_NM**2  = 4*68 + 16 + 400 = 688
      IFRAME = 5 + 3*MAX_NM               = 5 + 60           = 65
      r_sz   = MAX_STK * RFRAME            = 512 * 688        = 352256
      i_sz   = 1 + MAX_STK * IFRAME        = 1 + 512*65       = 33281
    """

    @pytest.fixture(scope="class")
    @classmethod
    def params(cls):
        from mobbrmsd import mobbrmsd_3ddp_so3
        p = mobbrmsd_3ddp_so3.driver_so3.so3_dfs_params()
        return dict(zip(("max_stk", "max_cs", "max_nm", "rframe", "iframe", "r_sz", "i_sz"), p))

    def test_max_stk(self, params):
        assert params["max_stk"] == 512

    def test_max_cs(self, params):
        assert params["max_cs"] == 68

    def test_max_nm(self, params):
        assert params["max_nm"] == 20

    def test_rframe_formula(self, params):
        expected = 4 * params["max_cs"] + 16 + params["max_nm"] ** 2
        assert params["rframe"] == expected

    def test_rframe_value(self, params):
        assert params["rframe"] == 688

    def test_iframe_formula(self, params):
        expected = 5 + 3 * params["max_nm"]
        assert params["iframe"] == expected

    def test_iframe_value(self, params):
        assert params["iframe"] == 65

    def test_r_sz_formula(self, params):
        assert params["r_sz"] == params["max_stk"] * params["rframe"]

    def test_r_sz_value(self, params):
        assert params["r_sz"] == 352256

    def test_i_sz_formula(self, params):
        assert params["i_sz"] == 1 + params["max_stk"] * params["iframe"]

    def test_i_sz_value(self, params):
        assert params["i_sz"] == 33281


# ---------------------------------------------------------------------------
# TestSO3DFSCorrectness — SO3 DFS stack does not corrupt state between calls
# ---------------------------------------------------------------------------

class TestSO3DFSCorrectness:
    """Verify SO3 mode gives physically correct results and no cross-call state leaks.

    Tests:
      - Self-RMSD is zero (working memory zeroed/reset between calls).
      - SO3 RMSD is non-negative for random pairs.
      - Multiple consecutive calls on the same mobbrmsd instance are consistent.
      - SO3 result matches vanilla B&B for small n_mol (2, 3) where both are exact.
    """

    @pytest.fixture(params=[2, 3])
    def small_setup(self, request):
        n_mol = request.param
        rng = numpy.random.default_rng(100 + n_mol)
        ms = molecular_system(mols=[molecules(n_apm=2, n_mol=n_mol)])
        x = rng.standard_normal((2 * n_mol, 3))
        y = rng.standard_normal((2 * n_mol, 3))
        return ms, x, y

    def test_self_rmsd_zero_so3(self, small_setup):
        ms, x, _ = small_setup
        val = mobbrmsd(mols=ms, use_so3=True).rmsd(x, x)
        assert val == pytest.approx(0.0, abs=1e-6)

    def test_rmsd_nonneg_so3(self, small_setup):
        ms, x, y = small_setup
        val = mobbrmsd(mols=ms, use_so3=True).rmsd(x, y)
        assert val >= 0.0

    def test_so3_matches_vanilla(self, small_setup):
        """For small n_mol both solvers are exact; results must agree within tolerance."""
        ms, x, y = small_setup
        rmsd_van = mobbrmsd(mols=ms, use_so3=False).rmsd(x, y)
        rmsd_so3 = mobbrmsd(mols=ms, use_so3=True).rmsd(x, y)
        assert rmsd_so3 == pytest.approx(rmsd_van, rel=1e-5, abs=1e-6)

    def test_consecutive_calls_consistent(self):
        """Two calls on the same instance with the same inputs must return identical RMSDs."""
        rng = numpy.random.default_rng(200)
        ms = molecular_system(mols=[molecules(n_apm=3, n_mol=3)])
        x = rng.standard_normal((9, 3))
        y = rng.standard_normal((9, 3))
        mobb = mobbrmsd(mols=ms, use_so3=True)
        r1 = mobb.rmsd(x, y)
        r2 = mobb.rmsd(x, y)
        assert r1 == pytest.approx(r2, abs=1e-10)

    def test_no_state_leak_between_pairs(self):
        """Results for pair (x,y) must not change when another pair is computed first."""
        rng = numpy.random.default_rng(300)
        ms = molecular_system(mols=[molecules(n_apm=2, n_mol=3)])
        x = rng.standard_normal((6, 3))
        y = rng.standard_normal((6, 3))
        x2 = rng.standard_normal((6, 3))
        y2 = rng.standard_normal((6, 3))
        mobb = mobbrmsd(mols=ms, use_so3=True)
        r_before = mobb.rmsd(x, y)
        mobb.rmsd(x2, y2)
        r_after = mobb.rmsd(x, y)
        assert r_before == pytest.approx(r_after, abs=1e-10)


# ---------------------------------------------------------------------------
# TestRunSO2 — SO2 B&B interface: d=2, use_so3=True
# ---------------------------------------------------------------------------

class TestRunSO2:
    """SO2 B&B interface: d=2, use_so3=True, greedy={False,True}."""

    @pytest.fixture
    def setup(self):
        cog = make_cogen(d=2, seed=7)
        mols = molecules(n_apm=3, n_mol=3)
        ms = molecular_system(mols=[mols])
        x, y = cog.generate_pair(3, 3, alpha=0.8, beta=1.0)
        return ms, x, y

    def test_rmsd_nonnegative_ao(self, setup):
        ms, x, y = setup
        val = mobbrmsd(mols=ms, d=2, use_so3=True, greedy=False).rmsd(x, y)
        assert val >= 0.0

    def test_rmsd_nonnegative_greedy(self, setup):
        ms, x, y = setup
        val = mobbrmsd(mols=ms, d=2, use_so3=True, greedy=True).rmsd(x, y)
        assert val >= 0.0

    def test_ao_and_greedy_agree(self, setup):
        ms, x, y = setup
        ao = mobbrmsd(mols=ms, d=2, use_so3=True, greedy=False).rmsd(x, y)
        gr = mobbrmsd(mols=ms, d=2, use_so3=True, greedy=True).rmsd(x, y)
        assert abs(ao - gr) < 1e-9

    def test_same_coords_zero_rmsd(self, setup):
        ms, x, _ = setup
        val = mobbrmsd(mols=ms, d=2, use_so3=True).rmsd(x, x)
        assert val < 1e-6

    def test_rotation_matrix_shape(self, setup):
        ms, x, y = setup
        res = mobbrmsd(mols=ms, d=2, use_so3=True).run(x, y, get_rotation=True)
        assert res.rot.shape == (4,)

    def test_rotation_matrix_is_orthogonal(self, setup):
        ms, x, y = setup
        res = mobbrmsd(mols=ms, d=2, use_so3=True).run(x, y, get_rotation=True)
        R = res.rot.reshape(2, 2)
        RRt = R @ R.T
        assert numpy.allclose(RRt, numpy.eye(2), atol=1e-5)

    def test_rotation_matrix_det_positive(self, setup):
        ms, x, y = setup
        res = mobbrmsd(mols=ms, d=2, use_so3=True).run(x, y, get_rotation=True)
        R = res.rot.reshape(2, 2)
        assert numpy.linalg.det(R) > 0.0

    def test_batch_run_shape_ao(self, setup):
        ms, _, _ = setup
        rng = numpy.random.default_rng(99)
        Xs = rng.standard_normal((5, 9, 2))
        mat = mobbrmsd(mols=ms, d=2, use_so3=True, greedy=False).batch_run(Xs)
        assert mat.shape == (5, 5)
        assert numpy.all(mat >= 0)

    def test_batch_run_shape_greedy(self, setup):
        ms, _, _ = setup
        rng = numpy.random.default_rng(99)
        Xs = rng.standard_normal((5, 9, 2))
        mat = mobbrmsd(mols=ms, d=2, use_so3=True, greedy=True).batch_run(Xs)
        assert mat.shape == (5, 5)
        assert numpy.all(mat >= 0)

    def test_batch_run_xy_shape(self, setup):
        ms, _, _ = setup
        rng = numpy.random.default_rng(99)
        Xs = rng.standard_normal((4, 9, 2))
        Ys = rng.standard_normal((3, 9, 2))
        mat = mobbrmsd(mols=ms, d=2, use_so3=True).batch_run(Xs, Ys)
        assert mat.shape == (3, 4)


# ---------------------------------------------------------------------------
# TestSO2Correctness — SO2 B&B gives exact results and no state leaks
# ---------------------------------------------------------------------------

class TestSO2Correctness:
    """Verify SO2 mode gives physically correct results for 2D RMSD.

    Tests:
      - Self-RMSD is zero.
      - SO2 RMSD is non-negative for random pairs.
      - SO2 matches vanilla B&B for small n_mol (2, 3) where both are exact.
      - Consecutive calls on the same instance return identical RMSDs.
      - No cross-call state leaks between pairs.
    """

    @pytest.fixture(params=[2, 3])
    def small_setup(self, request):
        n_mol = request.param
        rng = numpy.random.default_rng(100 + n_mol)
        ms = molecular_system(mols=[molecules(n_apm=2, n_mol=n_mol)])
        x = rng.standard_normal((2 * n_mol, 2))
        y = rng.standard_normal((2 * n_mol, 2))
        return ms, x, y

    def test_self_rmsd_zero_so2(self, small_setup):
        ms, x, _ = small_setup
        val = mobbrmsd(mols=ms, d=2, use_so3=True).rmsd(x, x)
        assert val == pytest.approx(0.0, abs=1e-6)

    def test_rmsd_nonneg_so2(self, small_setup):
        ms, x, y = small_setup
        val = mobbrmsd(mols=ms, d=2, use_so3=True).rmsd(x, y)
        assert val >= 0.0

    def test_so2_matches_vanilla(self, small_setup):
        """For small n_mol both solvers are exact; results must agree within tolerance."""
        ms, x, y = small_setup
        rmsd_van = mobbrmsd(mols=ms, d=2, use_so3=False).rmsd(x, y)
        rmsd_so2 = mobbrmsd(mols=ms, d=2, use_so3=True).rmsd(x, y)
        assert rmsd_so2 == pytest.approx(rmsd_van, rel=1e-5, abs=1e-6)

    def test_consecutive_calls_consistent(self):
        """Two calls on the same instance with the same inputs must return identical RMSDs."""
        rng = numpy.random.default_rng(200)
        ms = molecular_system(mols=[molecules(n_apm=3, n_mol=3)])
        x = rng.standard_normal((9, 2))
        y = rng.standard_normal((9, 2))
        mobb = mobbrmsd(mols=ms, d=2, use_so3=True)
        r1 = mobb.rmsd(x, y)
        r2 = mobb.rmsd(x, y)
        assert r1 == pytest.approx(r2, abs=1e-10)

    def test_no_state_leak_between_pairs(self):
        """Results for pair (x,y) must not change when another pair is computed first."""
        rng = numpy.random.default_rng(300)
        ms = molecular_system(mols=[molecules(n_apm=2, n_mol=3)])
        x = rng.standard_normal((6, 2))
        y = rng.standard_normal((6, 2))
        x2 = rng.standard_normal((6, 2))
        y2 = rng.standard_normal((6, 2))
        mobb = mobbrmsd(mols=ms, d=2, use_so3=True)
        r_before = mobb.rmsd(x, y)
        mobb.rmsd(x2, y2)
        r_after = mobb.rmsd(x, y)
        assert r_before == pytest.approx(r_after, abs=1e-10)

    def test_larger_nmol_correctness(self):
        """nmol=4 and nmol=5 with napm=2: SO2 B&B must match vanilla brute-force."""
        for n_mol in (4, 5):
            rng = numpy.random.default_rng(400 + n_mol)
            ms = molecular_system(mols=[molecules(n_apm=2, n_mol=n_mol)])
            x = rng.standard_normal((2 * n_mol, 2))
            y = rng.standard_normal((2 * n_mol, 2))
            rmsd_van = mobbrmsd(mols=ms, d=2, use_so3=False).rmsd(x, y)
            rmsd_so2 = mobbrmsd(mols=ms, d=2, use_so3=True).rmsd(x, y)
            assert rmsd_so2 == pytest.approx(rmsd_van, rel=1e-4, abs=1e-5), \
                f"n_mol={n_mol}: SO2={rmsd_so2} vs vanilla={rmsd_van}"

    def test_sp_dtype_correctness(self):
        """Single-precision 2D SO2 B&B must agree with double-precision result."""
        rng = numpy.random.default_rng(500)
        ms = molecular_system(mols=[molecules(n_apm=2, n_mol=3)])
        x64 = rng.standard_normal((6, 2))
        y64 = rng.standard_normal((6, 2))
        x32 = x64.astype(numpy.float32)
        y32 = y64.astype(numpy.float32)
        rmsd_dp = mobbrmsd(mols=ms, d=2, use_so3=True).rmsd(x64, y64)
        rmsd_sp = mobbrmsd(mols=ms, d=2, use_so3=True).rmsd(x32, y32)
        assert rmsd_sp == pytest.approx(rmsd_dp, rel=1e-3, abs=1e-4)


# ---------------------------------------------------------------------------
# TestSO2MST — minimum spanning tree via SO2 B&B, 2D
# ---------------------------------------------------------------------------

class TestSO2MST:
    """Verify SO2-accelerated MST for 2D point clouds."""

    @pytest.fixture
    def setup(self):
        rng = numpy.random.default_rng(42)
        ms = molecular_system(mols=[molecules(n_apm=2, n_mol=3)])
        Xs = rng.standard_normal((6, 6, 2))
        return ms, Xs

    def test_min_span_tree_shape(self, setup):
        ms, Xs = setup
        g = mobbrmsd(mols=ms, d=2, use_so3=True).min_span_tree(Xs)
        assert g.number_of_nodes() == 6
        assert g.number_of_edges() == 5

    def test_min_span_tree_weights_nonneg(self, setup):
        ms, Xs = setup
        g = mobbrmsd(mols=ms, d=2, use_so3=True).min_span_tree(Xs)
        assert all(w >= 0 for _, _, w in g.edges.data("weight"))

    def test_so2_mst_matches_vanilla_mst(self, setup):
        ms, Xs = setup
        g_so2 = mobbrmsd(mols=ms, d=2, use_so3=True).min_span_tree(Xs)
        g_van = mobbrmsd(mols=ms, d=2, use_so3=False).min_span_tree(Xs)
        w_so2 = sorted(w for _, _, w in g_so2.edges.data("weight"))
        w_van = sorted(w for _, _, w in g_van.edges.data("weight"))
        assert w_so2 == pytest.approx(w_van, rel=1e-4, abs=1e-5)

    def test_kruskal_mst_shape(self, setup):
        ms, Xs = setup
        g = mobbrmsd(mols=ms, d=2, use_so3=True).so3_kruskal_mst(Xs)
        assert g.number_of_nodes() == 6
        assert g.number_of_edges() == 5

    def test_kruskal_mst_matches_vanilla(self, setup):
        ms, Xs = setup
        g_k = mobbrmsd(mols=ms, d=2, use_so3=True).so3_kruskal_mst(Xs)
        g_v = mobbrmsd(mols=ms, d=2, use_so3=False).min_span_tree(Xs)
        w_k = sorted(w for _, _, w in g_k.edges.data("weight"))
        w_v = sorted(w for _, _, w in g_v.edges.data("weight"))
        assert w_k == pytest.approx(w_v, rel=1e-4, abs=1e-5)

    def test_prim_mst_shape(self, setup):
        ms, Xs = setup
        g = mobbrmsd(mols=ms, d=2, use_so3=True).so3_prim_mst(Xs)
        assert g.number_of_nodes() == 6
        assert g.number_of_edges() == 5

    def test_boruvka_mst_shape(self, setup):
        ms, Xs = setup
        g = mobbrmsd(mols=ms, d=2, use_so3=True).so3_boruvka_mst(Xs)
        assert g.number_of_nodes() == 6
        assert g.number_of_edges() == 5


# ---------------------------------------------------------------------------
# Tests for so2_constrained_ub: interval upper bound on the SO2 objective
#
# so2_constrained_ub(seq, x, y, theta1, theta2) returns
#   max_sigma  sum_i F_interval[i, sigma(i)]
# where F_interval[i,j] = max_{theta in [theta1, theta2]} (A_ij cos + B_ij sin).
#
# Key properties verified:
#  1. Upper bound: for any fixed theta in [theta1, theta2],
#       constrained_ub(theta1, theta2) >= constrained_ub(theta, theta)
#     (the point-interval bound equals the LAP at theta)
#  2. Monotone subinterval: [t1', t2'] subset [t1, t2]
#       => constrained_ub(t1', t2') <= constrained_ub(t1, t2)
#  3. Full-circle invariance: [0, 2pi] and [-pi, pi] both cover the circle,
#       so their bounds should be equal (both = sum of sqrt(A^2+B^2) via LAP).
#  4. Narrow-interval limit: as theta2 - theta1 -> 0,
#       constrained_ub(theta1, theta2) -> constrained_ub(theta_mid, theta_mid).
# ---------------------------------------------------------------------------

class TestSO2ConstrainedUb:
    """Tests for the interval upper bound so2_constrained_ub."""

    @pytest.fixture
    def driver(self):
        from mobbrmsd.mobbrmsd_2ddp_so3 import driver_so2
        return driver_so2

    def _make_flat_coords(self, n_apm, n_mol, seed):
        """Return (ms_seq, x_flat, y_flat) in Fortran column-major order."""
        rng = numpy.random.default_rng(seed)
        n_atoms = n_apm * n_mol
        x = rng.standard_normal((n_atoms, 2))
        y = rng.standard_normal((n_atoms, 2))
        from mobbrmsd.dataclass import molecules
        mols = molecules(n_apm=n_apm, n_mol=n_mol)
        m = mobbrmsd(d=2, mols=mols, use_so3=True)
        # f2py expects arrays in Fortran (column-major) order
        x_flat = numpy.asfortranarray(x).ravel(order='F').astype(numpy.float64)
        y_flat = numpy.asfortranarray(y).ravel(order='F').astype(numpy.float64)
        return m.ms_seq, x_flat, y_flat

    def test_upper_bound_on_point_samples(self, driver):
        """constrained_ub(t1,t2) >= constrained_ub(t,t) for sampled t in [t1,t2]."""
        TWO_PI = 2 * numpy.pi
        rng = numpy.random.default_rng(0)
        seq, x, y = self._make_flat_coords(n_apm=2, n_mol=3, seed=42)
        for _ in range(8):
            t1 = rng.uniform(0.0, TWO_PI)
            t2 = t1 + rng.uniform(0.1, 1.5)
            ub = driver.so2_constrained_ub(seq, x, y, t1, t2)
            for t in numpy.linspace(t1, t2, 30):
                pt = driver.so2_constrained_ub(seq, x, y, t, t)
                assert ub >= pt - 1e-10, (
                    f"upper bound violated: ub={ub:.8f} < point={pt:.8f} "
                    f"at theta={t:.4f}, interval=[{t1:.4f},{t2:.4f}]"
                )

    def test_monotone_subinterval(self, driver):
        """Halving the interval does not increase the bound."""
        TWO_PI = 2 * numpy.pi
        rng = numpy.random.default_rng(1)
        seq, x, y = self._make_flat_coords(n_apm=2, n_mol=4, seed=5)
        for _ in range(15):
            t1 = rng.uniform(0.0, numpy.pi)
            t2 = t1 + rng.uniform(0.1, numpy.pi)
            mid = 0.5 * (t1 + t2)
            ub_full = driver.so2_constrained_ub(seq, x, y, t1, t2)
            ub_left = driver.so2_constrained_ub(seq, x, y, t1, mid)
            ub_right = driver.so2_constrained_ub(seq, x, y, mid, t2)
            assert ub_left <= ub_full + 1e-12, (
                f"monotone violated: left half={ub_left:.8f} > full={ub_full:.8f}"
            )
            assert ub_right <= ub_full + 1e-12, (
                f"monotone violated: right half={ub_right:.8f} > full={ub_full:.8f}"
            )

    def test_full_circle_invariant(self, driver):
        """[0, 2pi] and [-pi, pi] both cover the full circle; bounds must be equal."""
        TWO_PI = 2 * numpy.pi
        seq, x, y = self._make_flat_coords(n_apm=3, n_mol=3, seed=11)
        ub_02pi = driver.so2_constrained_ub(seq, x, y, 0.0, TWO_PI)
        ub_pipi = driver.so2_constrained_ub(seq, x, y, -numpy.pi, numpy.pi)
        assert ub_02pi == pytest.approx(ub_pipi, rel=1e-10)

    def test_narrow_interval_limit(self, driver):
        """constrained_ub(t, t+eps) -> constrained_ub(t, t) as eps -> 0."""
        rng = numpy.random.default_rng(2)
        seq, x, y = self._make_flat_coords(n_apm=2, n_mol=3, seed=7)
        for _ in range(5):
            t = rng.uniform(0.0, 2 * numpy.pi)
            ub_pt = driver.so2_constrained_ub(seq, x, y, t, t)
            ub_narrow = driver.so2_constrained_ub(seq, x, y, t, t + 1e-7)
            assert ub_narrow >= ub_pt - 1e-10
            assert ub_narrow == pytest.approx(ub_pt, rel=1e-5, abs=1e-9)


# ---------------------------------------------------------------------------
# TestSO2DFS — σ-DFS B&B (so2_run_dfs, 2D analog of mod_so3_dfs)
#
# so2_run_dfs(seq, x, y, greedy=False) runs the σ-permutation DFS B&B using
# F_max = √(A²+B²) as the per-pair cost upper bound.  The solver is exact
# and must agree with the angle-bisection B&B (so3_run) for all n_mol.
# ---------------------------------------------------------------------------

class TestSO2DFS:
    """Tests for the σ-DFS B&B (so2_run_dfs)."""

    @pytest.fixture
    def driver(self):
        from mobbrmsd.mobbrmsd_2ddp_so3 import driver_so2
        return driver_so2

    def _seq(self, n_apm, n_mol):
        return numpy.array([n_apm, n_mol, 1], dtype=numpy.int32)

    def test_self_rmsd_zero(self, driver):
        """σ-DFS RMSD of a structure with itself must be zero."""
        rng = numpy.random.default_rng(10)
        for n_mol in (2, 3, 4):
            seq = self._seq(2, n_mol)
            x = rng.standard_normal((2 * n_mol, 2)).astype(numpy.float64)
            x_flat = x.ravel(order="F")
            rmsd = driver.so2_run_dfs(seq, x_flat, x_flat, greedy=False)
            assert rmsd == pytest.approx(0.0, abs=1e-6), f"n_mol={n_mol}: self-RMSD={rmsd}"

    def test_rmsd_nonneg(self, driver):
        """σ-DFS RMSD must be non-negative."""
        rng = numpy.random.default_rng(20)
        for n_mol in (2, 3, 4, 5):
            seq = self._seq(2, n_mol)
            x = rng.standard_normal((2 * n_mol, 2)).astype(numpy.float64)
            y = rng.standard_normal((2 * n_mol, 2)).astype(numpy.float64)
            rmsd = driver.so2_run_dfs(seq, x.ravel(order="F"), y.ravel(order="F"), greedy=False)
            assert rmsd >= 0.0, f"n_mol={n_mol}: RMSD={rmsd}"

    def test_dfs_matches_angle_bisection(self, driver):
        """σ-DFS and angle-bisection B&B must agree (both are exact solvers)."""
        rng = numpy.random.default_rng(30)
        for n_mol in (2, 3, 4, 5):
            seq = self._seq(2, n_mol)
            x = rng.standard_normal((2 * n_mol, 2)).astype(numpy.float64)
            y = rng.standard_normal((2 * n_mol, 2)).astype(numpy.float64)
            x_flat = x.ravel(order="F")
            y_flat = y.ravel(order="F")
            rmsd_dfs  = driver.so2_run_dfs(seq, x_flat, y_flat, greedy=False)
            rmsd_iso  = driver.so3_run_rmsd(seq, x_flat, y_flat, greedy=False)
            assert rmsd_dfs == pytest.approx(rmsd_iso, rel=1e-5, abs=1e-6), \
                f"n_mol={n_mol}: DFS={rmsd_dfs} iso={rmsd_iso}"
