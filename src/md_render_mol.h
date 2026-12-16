/*
md_render_mol.h

The molecular layer over md_render: turns representations of a system into
md_render batches. A compiler, not a renderer -- it owns nothing with a
lifetime:

  * The caller's per-atom arrays (positions, velocities, radii, colours,
    visibility, selection) are read in place, shared with every other GPU
    consumer of the system (GTO evaluation, interpolation, analysis).

  * What is derived from the topology for drawing (bonds grouped by kind,
    bond-order sticks, ring polygons, chain gaps, backbone control points,
    bead tables) lives in ONE caller-owned block of GPU memory. It is built in
    two steps so that the system is analysed once and the caller decides where
    the memory comes from and how long it lives:

        md_render_mol_plan_t plan;
        md_render_mol_plan(&plan, sys, temp);                  // host, in a temp scope
        md_gpu_mem_t mem = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, plan.size);
        md_render_mol_topo_t topo;
        md_render_mol_write(s, &topo, &plan, mem.gpu, content); // the upload
        ...
        md_gpu_free(s, topo.base);                               // the only "destroy"

    The topology is a plain value: copy it, keep one per system. Rebuild when
    sys->topology_version differs from topo.topology_version.

  * A representation is a plain struct passed every frame. md_render_mol_emit
    is pure and host-only: it records no GPU work and appends batches, which
    the caller can inspect, change or add to before md_render_view_draw.

  * Clusters (md_render's first level of culling) come with the topology:
    the atoms and the bonds are stored in cluster order, and emit hands that
    order and the cluster offsets to md_render. Bonded structures are cut
    into whole residues (a heavy one into the pieces of the level of
    detail, see the topology), packed up to 64 atoms and never across
    molecules, once. Small molecules (solvent, ions: at most MD_RENDER_MOL_SMALL atoms)
    diffuse, so their clusters are cells of a grid, rebuilt on the GPU by
    md_render_mol_update when the caller asks:

        md_render_mol_ctx_t kernels = md_render_mol_create(device, NULL);   // once per device
        md_gpu_addr_t       dyn     = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, topo.dynamic_size).gpu;
        ...
        md_render_mol_upload_state(s, positions, &state, content);
        md_render_mol_update(kernels, s, &topo, dyn, &atoms, MD_RENDER_MOL_UPDATE_REGROUP, content);
        n = md_render_mol_emit(&topo, dyn, &atoms, &rep, batches, cap);

    When to regroup is the caller's call: on a new frame of a trajectory,
    not for the steps interpolated between two frames (the grouping of the
    first is still a good one for those). Skipping it is never wrong, only
    slower: the bounds follow the positions regardless, the clusters just
    grow as the molecules spread. Before the first regroup the small
    molecules are grouped in molecule order.

  * What md_render draws is a copy of the atoms in cluster order, in the
    per-frame block: float4 (position, w) and the velocity per point,
    gathered by every md_render_mol_update. w is the point's type
    (its atom's, topo.atom_type), or its radius when the caller gives radii per atom
    (packed, topo.packed_points: 10 bits an axis, the radii the topology's). Read through the cluster order
    instead, the caller's arrays in file order cost a scattered fetch in
    every pass over the elements; the copy costs one per position change.
    Everything per atom that is not geometry (colours, palette indices,
    visibility, selection) is read in place, through the point's atom
    (attr_index = atom_order), and picks report atoms. The update must run
    after every change of positions, velocities or radii.

  * The positions can be the caller's, or frames of a trajectory resident on
    the GPU (see Frames): each uploaded once, quantized, and interpolated by
    the update with the velocities of the curve, so nothing is uploaded or
    interpolated on the host per step.

  * Only the resident atoms have points: what the representations may show,
    given to md_render_mol_plan. The rest (water no representation shows)
    costs nothing past the plan: no point, no cluster, no bond, no frame
    data, no regroup, no copy. Per-atom arrays (colours, visibility,
    selection, the caller's positions) stay indexed by atom.

  * Radii come from the system's particle types and stay a table as long as
    they can: the topology holds each point's type and a radius per type
    (sys->atom.type.radius when planned), and md_render takes a point's
    radius from that table when it draws. A changed radius per type is the
    table and nothing else (MD_RENDER_MOL_UPDATE_RADII copies it in); a
    radius per atom (size by a property) is the caller's array,
    md_render_mol_atoms_t.radius, gathered into the copy by every update.

  * The cartoon is md_render's splines through the protein backbone: a
    control point per residue (its CA), the ribbon's axis per control point
    computed by every update (with memory across updates, so it does not flip
    with thermal noise), and its profile per control point from the
    secondary structure and the representation's scales
    (md_render_mol_cartoon_profile, when either changes). As md_gl's
    cartoon: a coil tube, helix and sheet bands, blended over the residues
    where the structure changes.

  * The cartoon of a lipid is viamd's (cartoon_glyphs): a sphere for each
    head, a tube for each tail, a slab for the ring system of a sterol, on
    derived points (see the topology).

  * The cartoon of a nucleic acid is viamd's (cartoon_glyphs), after Lindow
    et al. (Interactive Visualization of RNA and DNA Structures, 2019): a
    flat band through the C4' of each nucleotide (md_render's splines,
    through their control points), its faces towards the base; the sugar
    ring and each ring of the base a polygon of their atoms (a purine two,
    side by side); a stick from the C1' to the base. Nothing is derived but
    the band's axes (by every update): the corners are the atoms' points.

Implemented: SPACEFILL, LICORICE, BALL_AND_STICK, BONDS over bonds grouped by
kind, each kind in a style of its own (md_render_mol_bond_style_t; by default
md_gl's BOND DASHES); CARTOON
of proteins and of atomistic nucleic acids; the gaps of the chains, dashed
(md_render_mol_rep_t.chain_gaps); the bond orders (bond_orders: double and
triple bonds, the circles of aromatic rings, the dashed partners of
delocalized bonds), small molecules' too; the bonds of a frame where they
are not the system's (bonds formed and broken, and the chemistry of the
region they change: md_render_mol_bonds_t).
The cartoon of lipids and of coarse grained nucleic acids (the ideal
rings of a Martini base), on derived points. RIBBONS of proteins.
*/

#ifndef MD_RENDER_MOL_H
#define MD_RENDER_MOL_H

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>

#include <md_render.h>
#include <core/md_allocator.h>
#include <core/md_bitset.h>

struct md_system_t;
struct md_system_state_t;
struct md_unitcell_t;
struct md_bond_delta_t;
struct md_chem_delta_t;

#ifdef __cplusplus
extern "C" {
#endif

/* Bonds are drawn by kind (md_bond_kind_t), each kind on its own: the
   topology's bonds are grouped by MD_RENDER_MOL_BOND_KIND(kind), the three
   bits of the kind, and a representation chooses which kinds it draws with a mask of them:
   MD_RENDER_MOL_BONDS(MD_BOND_KIND_HYDROGEN). */
#define MD_RENDER_MOL_BOND_KIND(kind)   ((uint32_t)(kind) >> 5)
#define MD_RENDER_MOL_BOND_KIND_COUNT   8
#define MD_RENDER_MOL_BONDS(kind)       (1u << MD_RENDER_MOL_BOND_KIND(kind))
#define MD_RENDER_MOL_BONDS_ALL         ((1u << MD_RENDER_MOL_BOND_KIND_COUNT) - 1u)

/* The style of a kind of bond: the caller's data, a table of
   MD_RENDER_MOL_BOND_KIND_COUNT entries by MD_RENDER_MOL_BOND_KIND, read by
   md_render_mol_emit (not kept). Lengths relative to the radius r of the
   representation's sticks, so that one table serves every representation.
   Dashed (dash > 0): md_render's dashed capsules, run between the surfaces
   of the representation's spheres at the atoms (the joints of a licorice,
   the balls of a ball and stick; the sticks' radius for BONDS), so that none
   is hidden or cut by one. The covalent entry's radius and colour go to the
   double and triple bonds' sticks too, its colour to the aromatic circles
   and the partners. */
typedef struct md_render_mol_bond_style_t {
    float    radius;       /* times r; 0: not drawn                                */
    float    dash, gap;    /* times r; dash 0: solid                               */
    uint32_t color;        /* RGBA8, the whole kind's; 0: the atoms' (the rep's
                              colour)                                              */
} md_render_mol_bond_style_t;

/* The default: md_gl's BOND DASHES, the kinds that are not covalent dashed so
   that they are told apart and the stronger reads as the stronger: the
   thicker, the more of its length covered, the longer its dashes.
                    radius    dash    gap     covered
     COORDINATE     0.70 r    2.0 r   0.8 r   71 %    nearly a stick
     IONIC          0.55 r    1.5 r   0.8 r   65 %
     HYDROGEN       0.45 r    0.9 r   0.9 r   50 %    even dashes
     HALOGEN        0.45 r    1.6 r   1.6 r   50 %    as strong, longer dashes
     CONTACT        0.35 r    0.5 r   1.1 r   31 %    dotted
     the others     1.00 r    solid
   All in the atoms' colours. md_gl's dashes for those others, to dash every
   kind: 1.00 r, 2.4 r, 0.6 r (80 %). Copy it to change it. */
extern const md_render_mol_bond_style_t md_render_mol_bond_styles[MD_RENDER_MOL_BOND_KIND_COUNT];

/* Molecules of at most this many atoms are "small": regrouped by position on
   every update instead of by the topology once */
#define MD_RENDER_MOL_SMALL 16

/* Levels of spacefill's level of detail, at most (md_render_mol_topo_t) */
#define MD_RENDER_MOL_LOD_LEVELS 6
/* Each level's band the one before's times this: its points stand for up to 4 of the one before's, their radius
   4^(1/3) the radius of those, as many pixels across where they take over */
#define MD_RENDER_MOL_LOD_STEP 0.62996f

/* The cartoon's rings of nucleotides: 3 .. 7 atoms (MD_RING_MAX_SIZE), a
   batch for each size there is */
#define MD_RENDER_MOL_RING_SIZES 5

/* =========================================================================
   Kernels
   ========================================================================= */

/* The GPU work of the layer (md_render_mol_update) needs compiled kernels: a
   context holding those and nothing else. One per device, shared by every
   system and view. */
typedef struct md_render_mol* md_render_mol_ctx_t;

md_render_mol_ctx_t md_render_mol_create(md_gpu_device_t device, md_allocator_i* alloc);
void                md_render_mol_destroy(md_render_mol_ctx_t kernels);

/* =========================================================================
   Topology: one caller-owned block per system
   ========================================================================= */

/* The bond orders of a set of bonds (md_gl's): the thinner sticks of the
   double and triple bonds, the circles of the aromatic rings, the dashed
   partners of the delocalized bonds. Between atoms, which a frame's points
   are through the update's map (each atom's point of the order it gathered:
   so they follow the small molecules' regroups); all of them resident. The
   system's in the topology (topo.orders), a frame's own where its bonds are
   not the system's in md_render_mol_bonds_t, in the same form. Each with an
   id, what a pick of it reports. */
typedef struct md_render_mol_orders_t {
    /* The double and triple bonds (covalent, of order 2 and 3, neither
       aromatic nor delocalized), the doubles first. A double's plane is that
       of its sp2 centres: the atoms by its ends that give it (md_gl's), its
       side (md_render's) the update's. */
    uint32_t      order_count[2];          /* doubles, triples                        */
    md_gpu_addr_t order_atoms;             /* uint32 [2 * (doubles + triples)]        */
    md_gpu_addr_t order_points;            /* ... their points, the update's (what is
                                              drawn: md_render reads points)          */
    md_gpu_addr_t order_id;                /* uint32 per bond                         */
    md_gpu_addr_t order_ref;               /* internal: uint32 [4] per double, two atoms
                                              by either end (UINT32_MAX: none)        */

    /* The aromatic rings' circles: aromatic rings each of whose atoms is
       bonded to the next by a covalent bond; per size those of a fused
       aromatic system (MD_RING_FLAG_FUSED_AROMATIC: dashed) last. Their
       corners' atoms in order around them. */
    uint32_t      aromatic_count[MD_RENDER_MOL_RING_SIZES];    /* of 3 + k atoms     */
    uint32_t      aromatic_dashed[MD_RENDER_MOL_RING_SIZES];   /* of them, the last  */
    md_gpu_addr_t aromatic_atoms[MD_RENDER_MOL_RING_SIZES];    /* uint32 [(3 + k) * count] */
    md_gpu_addr_t aromatic_points[MD_RENDER_MOL_RING_SIZES];   /* ... their points, the update's */
    md_gpu_addr_t aromatic_id[MD_RENDER_MOL_RING_SIZES];       /* uint32 per ring    */

    /* The dashed partners: of the delocalized bonds (carboxylate, nitro,
       guanidinium, phosphate, ...) and of the aromatic bonds no circle
       covers. The atoms by its ends that give its side (within the group:
       towards the next delocalized bond of its centre; along the ring; else
       the plane) are internal, the side (md_render's, with the miters of its
       ends) the update's. */
    uint32_t      partner_count;
    md_gpu_addr_t partner_atoms;           /* uint32 [2 * partner_count]              */
    md_gpu_addr_t partner_points;          /* ... their points, the update's          */
    md_gpu_addr_t partner_id;              /* uint32 per partner                      */
    md_gpu_addr_t partner_ref;             /* internal: uint32 [2] per partner        */

    /* internal: the update's sides, float4 per double then per partner: in
       a frame's block (md_render_mol_bonds_t); the topology's in the
       per-frame block (0 here) */
    md_gpu_addr_t side;
} md_render_mol_orders_t;

typedef struct md_render_mol_topo_t {
    md_gpu_addr_t base;            /* the block; md_gpu_free(stream, base) frees it    */
    uint64_t      size;
    uint64_t      topology_version;/* of the system it was planned from               */
    uint64_t      dynamic_size;    /* bytes of the per-frame block: the copy that is
                                      drawn, and the update's scratch                */
    uint64_t      dynamic_size_velocity; /* ... when md_render_mol_atoms_t.velocity is
                                      given (the velocities are copied too), or
                                      velocity_dt (derived)                          */
    uint32_t      atom_count;      /* the system's: per-atom arrays are this long     */
    uint32_t      packed_points;   /* the copy of the per-frame block packed: per
                                      point 10 bits an axis in the box of its block
                                      of 64 (md_render_points_t.packed), 4.25 bytes;
                                      radii from the topology (the static points'
                                      types, the runs' templates), the level of
                                      detail's alone 4 bytes more; velocities 4
                                      bytes, in boxes alike. 0: float4 and half3
                                      per point (MDR_FLOAT_POINTS=1 at the plan)     */
    uint32_t      point_count;     /* the resident atoms: what has a point, what
                                      frames hold (atom_count when all are)          */
    md_gpu_addr_t resident;        /* internal: the resident atoms as bits and ranks;
                                      0 when all are                                 */
    md_gpu_addr_t regroups;        /* internal: a word the regroups count in (a copy
                                      gathered before the last one is in the old order) */

    /* Particle types and radii, per atom */
    uint32_t      type_count;              /* entries a radius table has: sys->atom.type.count */
    md_gpu_addr_t atom_type;               /* uint16 per static point (the first
                                              point_count - small_atom_count): its
                                              atom's type (a small molecule's: its kind's) */
    md_gpu_addr_t type_radius;             /* float [type_count]: each type's radius   */

    /* The resident atoms in cluster order: residue clusters first, then one
       cluster per grid cell (grid_cells of them, some empty) for the small
       molecules. Point p (of the per-frame copy) is atom atom_order[p], but
       the small molecules' points (from point_count - small_atom_count on)
       and the derived points: those are their runs'
       (md_render_mol_point_runs, md_render_mol_derived_runs), not held here,
       and the level of detail's after them are at their index less
       small_atom_count + derived_count. */
    md_gpu_addr_t atom_order;              /* uint32 [point_count - small_atom_count +
                                              lod_point_count]:
                                              point -> atom (the other way, for the atoms
                                              asked: md_render_mol_points_of, from the
                                              topology; no map of every atom is kept);
                                              of a derived point the atom it stands for  */
    md_gpu_addr_t static_runs;             /* internal: uint32 [2] per run of the static
                                              points of consecutive atoms, by its first
                                              atom: the atom, the point. With the small
                                              molecules' records an atom's point, no map */
    uint32_t      static_run_count;
    uint32_t      small_search[2]; /* internal: an atom's small molecule is within
                                      [0] before and [1] after the last whose
                                      record's atom is at most it                   */
    uint32_t      atom_cluster_count;
    md_gpu_addr_t atom_cluster_offset;     /* uint32 [atom_cluster_count + 1]          */

    /* Bonds, grouped by kind: kind k (MD_RENDER_MOL_BOND_KIND) is bonds
       kind_offset[k] .. kind_offset[k + 1], in cluster order: with the
       cluster of their first atom's (64 at most per cluster); the covalent
       bonds within small molecules last, by grid cell. Between points, not
       atoms (atom_order maps back); the order within a kind changes with
       every regroup. The covalent bonds come first. The bonds within small
       molecules are held once per kind of molecule (md_render_runs_t: the
       kinds' bonds, and a record per molecule), not one by one: neither in
       bond_pairs nor in bond_ids, whose words skip them (bond_word_offset). */
    uint32_t      bond_count;
    uint32_t      bond_kind_offset[MD_RENDER_MOL_BOND_KIND_COUNT + 1];
    uint32_t      bond_word_offset[MD_RENDER_MOL_BOND_KIND_COUNT + 1];   /* each kind's first
                                              word of bond_pairs and bond_ids          */
    md_gpu_addr_t bond_pairs;              /* the points, compact (md_render_batch_t.
                                              index_base): uint32 per bond held then
                                              the escapes' pairs, uint32 [128 *
                                              bond_escape_runs]; each kind's from word
                                              bond_word_offset[kind]                     */
    md_gpu_addr_t bond_base;               /* uint32 per run of 64 of a kind's bonds: its
                                              index_base, from bond_run_offset[kind]     */
    uint32_t      bond_run_offset[MD_RENDER_MOL_BOND_KIND_COUNT + 1];
    uint32_t      bond_escape_runs;        /* runs whose pairs are whole (far apart, or
                                              rewritten by the regroups)                 */
    md_gpu_addr_t bond_ids;                /* uint32 per bond held: index in sys->bond  */
    uint32_t      bond_cluster_count[MD_RENDER_MOL_BOND_KIND_COUNT];
    md_gpu_addr_t bond_cluster_offset[MD_RENDER_MOL_BOND_KIND_COUNT];   /* uint32 [count + 1],
                                                       relative to the kind's first bond */

    /* The protein backbone, for the cartoon: a control point per residue
       whose CA, C and O are resident (not in a small molecule), in the order
       of sys->protein_backbone; a range of it cut where a residue lacks them.
       backbone_index is an md_render SPLINES index over the points: the CA's
       point, MD_RENDER_SPLINE_FIRST and _LAST on each piece's ends (a piece
       of one residue is left out). The points never move with a regroup. */
    uint32_t      backbone_count;          /* control points                           */
    uint32_t      backbone_chain_count;    /* pieces                                   */
    md_gpu_addr_t backbone_index;          /* uint32 [backbone_count]: point | flags   */
    md_gpu_addr_t backbone_segment;        /* uint32 [backbone_count]: index in
                                              sys->protein_backbone.segment            */
    md_gpu_addr_t backbone_carbonyl;       /* internal: uint2 per control point, the
                                              points of its C and O                    */
    md_gpu_addr_t backbone_chain;          /* internal: uint32 [backbone_chain_count + 1],
                                              each piece's first control point         */

    /* The nucleic acids, for the cartoon: the atomistic ranges of
       sys->nucleic_backbone. The band: a control point per nucleotide whose
       C4' is resident (not in a small molecule), in pieces as the protein's
       (nucleic_index an md_render SPLINES index over the points). The
       rings: those of sys->ring with the C1' (the sugar) or with the atom
       bonded to it outside the sugar (the glycosidic N), and the rings fused
       to that one, every atom resident; from the C1' of the sugar, from a
       carbon of a base ring (the corner whose colour the polygon takes, as
       md_gl's slabs). The sticks: the C1' and the glycosidic N of a
       nucleotide with both rings. All between points, and each with the
       index of its nucleotide in sys->nucleic_backbone.segment. */
    uint32_t      nucleic_count;           /* control points of the band               */
    md_gpu_addr_t nucleic_index;           /* uint32 [nucleic_count]: C4' point | flags */
    md_gpu_addr_t nucleic_segment;         /* uint32 [nucleic_count]                   */
    md_gpu_addr_t nucleic_face;            /* internal: uint32 [nucleic_count], the
                                              point the band faces (the glycosidic N,
                                              else the C1'; UINT32_MAX for none)       */
    uint32_t      ring_count[MD_RENDER_MOL_RING_SIZES];    /* of 3 + k corners        */
    md_gpu_addr_t ring_points[MD_RENDER_MOL_RING_SIZES];   /* uint32 [(3 + k) * count]:
                                              the corners' points in order around it   */
    md_gpu_addr_t ring_segment[MD_RENDER_MOL_RING_SIZES];  /* uint32 [count]           */
    uint32_t      stick_count;
    md_gpu_addr_t stick_points;            /* uint32 [2 * stick_count]: C1', N          */
    md_gpu_addr_t stick_segment;           /* uint32 [stick_count]                     */
    /* The rods, the cartoon's nucleotides far away (cartoon.tube): a
       nucleotide with a base ring, from its C1' (coarse grained: the C4')
       to the base's ring atom farthest from the glycosidic N in bonds (a
       purine's N1, a pyrimidine's C4: the pair's two rods meet between the
       bases). The
       key: per nucleotide (segment) the point standing for it in the
       handover (md_render_fade_t BY_ID): its C4', else its C1', else 0. */
    uint32_t      rod_count;
    md_gpu_addr_t rod_points;              /* uint32 [2 * rod_count]: C1', the base's far atom */
    md_gpu_addr_t rod_segment;             /* uint32 [rod_count]                       */
    uint32_t      nucleotide_count;        /* sys->nucleic_backbone.segment.count      */
    md_gpu_addr_t nucleotide_key;          /* uint32 [nucleotide_count]                */

    /* The gaps of the chains, md_gl's: per break (a residue with
       MD_RESIDUE_FLAG_BREAK_AFTER) the cartoon's, where a side has a
       cartoon: from its end (the CA's or C4''s point, where the spline
       ends) to the other's, or to the atom a link would join on a side
       without one; then the links': between the atoms a link would join
       (md_system_chain_break_atoms). Both ends resident and not in a small
       molecule. Each with the residue before the break. */
    uint32_t      gap_count[2];            /* the cartoon's, the links'                */
    md_gpu_addr_t gap_points;              /* uint32 [2 * (gap_count[0] + gap_count[1])]:
                                              the cartoon's first                      */
    md_gpu_addr_t gap_residue;             /* uint32 per gap: index in sys->residue     */

    /* The bond orders of the system's bonds (md_chem's flags), small
       molecules' too: ids the bonds' indices in sys->bond, the rings' in
       sys->ring (MD_RING_FLAG_AROMATIC). single_bonds: a bitset over
       sys->bond (uint32 words), set for all but the double and triple bonds
       (what the sticks of the covalent kind draw with the bond orders); 0
       without any. */
    md_render_mol_orders_t orders;
    md_gpu_addr_t single_bonds;

    /* The lipids, for the cartoon (viamd's cartoon_glyphs), on derived
       points, each lipid's taken whole about its first head atom. A sphere
       per head at the centre of its heavy atoms (beads), its radius the
       point's w: 1.6 cbrt(n) for n heavy atoms (4 per bead) in [1.8, 7]; a
       head that splits at its phosphate (the head group and the backbone the
       tails hang off) is one sphere or one per part, the representation's
       choice. A lipid whose heads and tails are not known: one sphere. A
       tube per tail from its head's (part's) centre over the atom it hangs
       off along its spine, a control point per two atoms or per bead, on to
       the other head of a spanning chain: a chain's 1.1 round; a sterol's
       ring system a slab (sections through its rings, 1 thick and 2 wide in
       their plane, laid out from the reference positions), and its side
       chain on as a chain; one not laid out a round tube, 1.5. */
    uint32_t      lipid_sphere_count[3];   /* always, a split head as one, its parts   */
    md_gpu_addr_t lipid_spheres;           /* uint32 per sphere: its point, the three
                                              lists one after the other                */
    uint32_t      lipid_tube_count[3];     /* control points: chains, ring systems as
                                              round tubes, as slabs                    */
    md_gpu_addr_t lipid_tubes;             /* uint32 per control point: an md_render
                                              SPLINES index, the three one after the
                                              other                                    */
    md_gpu_addr_t lipid_slab_profile;      /* float4 per control point of the slabs:
                                              md_render's profile (Angstrom)           */
    md_gpu_addr_t lipid_slab_side;         /* internal: uint32 per control point of the
                                              slabs, the point its axis points at      */

    /* Derived points: each a weighted sum of resident atoms, taken at their
       images nearest the first one's (where the update has a cell: the
       frames'), written by every update after the atoms' points: points
       point_count .. point_count + derived_count - 1. Each stands for an
       atom (atom_order: its colour, visibility, state, pick). The cartoons
       of lipids and of coarse grained nucleic acids are made of them. An
       atom of a small molecule moves among the points with every regroup,
       and the derived points find it where it is now (mixed_point: its
       molecule's first point). Held as runs of templates: derived point d
       is of run r, the last whose start <= d (a hint per 64), entry
       template[t] + d - start[r] of its template t. A run of one mixed
       molecule's derived points (alike for every molecule of its pattern:
       a template held once) has its members as places in the molecule; the
       others' templates are their own, members as references. */
    uint32_t      derived_count;
    uint32_t      derived_run_count;
    uint32_t      derived_template_count;
    uint32_t      derived_entry_count;     /* the templates' derived points            */
    md_gpu_addr_t derived_run_start;       /* internal: uint32 [derived_run_count + 1]: its first */
    md_gpu_addr_t derived_run_info;        /* internal: uint4 per run: its atoms' base, its
                                              molecule (mixed_point's index), its template
                                              (bit 31: of places in a mixed molecule), 0:
                                              the records of md_render_mol_derived_runs */
    md_gpu_addr_t derived_run_hint;        /* internal: per 64 derived points + 1: the run of the first */
    md_gpu_addr_t derived_template;        /* internal: uint4 [template_count + 1]: its entries, 0,
                                              its first entry, 0                       */
    md_gpu_addr_t derived_attr;            /* internal: uint32 per entry: the atom it stands
                                              for, less its run's base (atom_order holds
                                              none for the derived points)              */
    md_gpu_addr_t derived_offset;          /* internal: uint32 [entry_count + 1]: its first member */
    md_gpu_addr_t derived_member;          /* internal: uint32 per member: its place in the run's
                                              molecule (0..15), or its point as a reference
                                              (a static one, or bit 31 and a mixed
                                              molecule, bits 4..30, and the place in it,
                                              0..3); the first the reference           */
    md_gpu_addr_t derived_weight;          /* internal: float per member               */
    md_gpu_addr_t derived_radius;          /* internal: float per entry, the w it is
                                              written with (a sphere's radius)         */

    /* Spacefill's level of detail (its `lod` band): levels of spheres,
       each over runs of the static atoms of one molecule, each level
       coarser than the one before, written by every update after the
       derived points (level j's point k is point point_count +
       derived_count + lod_first[j] + k). At the centroid of its atoms
       (their images nearest the first's, as the derived points take
       theirs), its w the radius of the sphere of their projected area: of
       the ellipsoid of the centres' covariance C with the atoms' mean r^2
       (at scale 1) in each axis, whose semi-axes a_i^2 = 5 l_i of C +
       r^2/5, its mean projection about pi sqrt((a^2b^2 + b^2c^2 +
       c^2a^2)/3) (a ball's sqrt(5/3 Rg^2 + r^2), an elongated piece's
       less); 0, and not drawn, where that is more than 4 times the radius
       of its atoms packed (rms r times the cube root of their count): atoms
       far apart, which a file called one molecule.
         The first level runs over the atoms in their order within each
       atom cluster: a residue (its atoms of one molecule), or a molecule's
       run of atoms of no residue, is a sphere while it weighs at most
       16, where an atom weighs its volume in carbons ((r / 1.7)^3) and a
       hydrogen nothing (an amino acid's 3 to 12, a sugar's); a heavier one
       is cut into pieces of consecutive atoms, about equal and at most 10
       each (a lipid's head, its glycerol, its tails a few carbons at a
       time; a molecule of no residues, a few atoms at a time), a piece also
       ending where the next heavy atom is not within two bonds of it, a
       hydrogen going with the heavy atom before it. Consecutive light ones
       of a molecule, bonded, merge up to 10 (a glycine and its neighbour).
       Each next level runs over the points of the one before, a cluster's
       at a time: up to 4 consecutive, about equal, ending where the next is
       not within two bonds of the run (one of atoms of no bonds, a model of
       beads unbonded, joining its neighbour in the molecule's order); a
       level of more than 3/4 of the points it runs over is not made. A cluster of one point (a molecule down to
       one sphere) has none at the next: its point stays, at every distance
       past its level. Up to MD_RENDER_MOL_LOD_LEVELS levels, while there
       are clusters of more than one; none at all where the first would be
       more than half the atoms (a system without bonds).
         A point stands for an atom (atom_order): the first's of its first
       residue (or piece) the CA, else its first carbon, else its first
       heavy atom (or bead), else its first: coloured by element, a carbon's
       grey is the colour nearest a residue's mix on average. A filter of
       side chains leaves an amino acid's sphere out. Its id (lod_residue)
       the residue of its first atom, UINT32_MAX for none: the pick's
       (MD_RENDER_MOL_HIT_RESIDUE).
         Each level's points: first those of clusters of more than one
       (lod_keyed of them, in lod_keyed_clusters), each with a point at the
       next level that stands for it, then the rest. lod_key[0] gives each
       static atom's point (points 0 .. point_count - small_atom_count - 1)
       its first level's point, and lod_key[j] each of level j's first
       lod_keyed[j - 1] points its point at level j + 1, as the batch of its
       own level numbers the points (from its first: lod_count[j - 1] + k);
       lod_key[0] the other points (small molecules', derived) themselves:
       the key of their fade (md_render_fade_t.key), so each hands over
       whole. A point never spans clusters of the level before, so its key
       point lies within their bounds. */
    uint32_t      lod_levels;                                   /* 0: none            */
    uint32_t      lod_point_count;                              /* all levels'        */
    uint32_t      lod_first[MD_RENDER_MOL_LOD_LEVELS];
    uint32_t      lod_count[MD_RENDER_MOL_LOD_LEVELS];
    uint32_t      lod_keyed[MD_RENDER_MOL_LOD_LEVELS];          /* 0 at the last      */
    uint32_t      lod_cluster_count[MD_RENDER_MOL_LOD_LEVELS];  /* up to 64 consecutive,
                                                                   within a molecule   */
    uint32_t      lod_keyed_clusters[MD_RENDER_MOL_LOD_LEVELS];
    md_gpu_addr_t lod_cluster_offset[MD_RENDER_MOL_LOD_LEVELS]; /* uint32 [count + 1] */
    md_gpu_addr_t lod_key[MD_RENDER_MOL_LOD_LEVELS];            /* uint32: [0] per point
                                                                   and derived point, [j]
                                                                   per keyed of level j */
    md_gpu_addr_t lod_range;               /* internal: uint2 per point, its static
                                              points [begin, end)                       */
    md_gpu_addr_t lod_residue;             /* uint32 per point                          */
    md_gpu_addr_t lod_bond;                /* internal: float per static point, half of each
                                              of its bonds summed (covalent radii): the
                                              colours' weights (md_render_mol_lod_colors) */

    /* The small molecules, regrouped by md_render_mol_update */
    uint32_t      small_molecule_count;
    uint32_t      small_atom_count;        /* the tail of the points (runs)             */
    uint32_t      small_bond_count;        /* the tail of the covalent bonds: runs, a
                                              molecule each (md_render_runs_t)          */
    uint32_t      grid_cells;              /* the last clusters of the atoms (and of the
                                              covalent bonds, when small_bond_count)    */
    uint32_t      mixed_bond_count;        /* other bonds touching small molecules:
                                              their points follow every regroup         */
    md_gpu_addr_t small_tables;            /* internal: their kinds, and each one's record
                                              (in the last grouping's order)            */
    uint32_t      kind_count;              /* internal: the kinds of small molecule     */
    uint32_t      kind_atom_count;         /* internal: their atoms and bonds            */
    uint32_t      kind_bond_count;
    md_gpu_addr_t mixed_point;             /* internal: uint32 per mixed molecule (a
                                              small one with mixed bonds or whose atoms
                                              derived points read): its first point now;
                                              0 without them                            */
    uint32_t      mixed_molecule_count;
    uint32_t      instance;                /* internal: md_render_mol_write's, one per
                                              write (a copy or frames made for another
                                              topology written at the same base are
                                              not this one's)                           */
} md_render_mol_topo_t;

/* Host side of a topology to be written: the block's image in the caller's
   temp scope, and the byte size to allocate. Valid until that scope ends. */
typedef struct md_render_mol_plan_t {
    uint64_t             size;
    md_render_mol_topo_t layout;   /* addresses are offsets from 0                     */
    const void*          data;     /* [size] bytes                                     */
} md_render_mol_plan_t;

/* The resident atoms: the members of `resident` (NULL: every atom). The
   rest have no point: nothing of them is read, uploaded, interpolated or
   drawn, and bonds with an end among them are left out. Make it the union of
   what the representations may show (a selection that changes with the
   frame contributes its scope, not its current members): water no
   representation shows costs nothing. A small molecule keeps the members
   among its atoms. A change of the set is a new plan. */
bool md_render_mol_plan(md_render_mol_plan_t* out, const struct md_system_t* sys, const md_bitset_t* resident, md_temp_scope_t temp);

/* Uploads the plan into [base, base + plan->size) and writes the topology
   value. Bumps content[MD_RENDER_CONTENT_GEOMETRY] when `content` is given. */
bool md_render_mol_write(md_gpu_stream_t stream, md_render_mol_topo_t* out, const md_render_mol_plan_t* plan,
                         md_gpu_addr_t base, uint64_t content[MD_RENDER_CONTENT_COUNT]);

/* =========================================================================
   Bonds of a frame: where they are not the system's
   ========================================================================= */

/* A frame whose bonds are not the system's (bonds formed and broken:
   md_bond_delta_t) has a chemistry of its own where they changed, its
   region (md_chem_delta_t). The sticks of the representations (LICORICE,
   BALL_AND_STICK, BONDS) draw the system's bonds less those this hides, and
   the frame's own: its bonds of the region and those it formed, with their
   orders. One block in the caller's memory, the same for update (the sides
   of its orders) and emit; md_render_mol_bonds_plan writes it. Ids are the
   caller's, what picks report: md_chem_delta_t's (a bond of the system by
   its index, one formed sys->bond.count + its index in the delta; a ring
   md_ring_data_count(&sys->ring) + its index in the delta's). */
typedef struct md_render_mol_bonds_t {
    /* Bitsets (uint32 words, bit i of word i / 32) of the system's bonds
       and rings drawn: over sys->bond (its interactions after its bonds),
       clear for those broken and those of the region (the frame's own); over
       sys->ring, clear for the circles of the rings that are not the
       frame's (an atom in the region, a bond broken) */
    md_gpu_addr_t          bond_visible;
    md_gpu_addr_t          ring_visible;
    /* The frame's own bonds drawn as one stick each (all but its double and
       triple bonds): uint32 atom indices, two per pair, those of bond kind k
       at pair_offset[k] .. pair_offset[k + 1]; each with its id */
    md_gpu_addr_t          pairs;
    md_gpu_addr_t          pair_points;    /* their points, the update's (drawn) */
    md_gpu_addr_t          pair_id;
    uint32_t               pair_offset[MD_RENDER_MOL_BOND_KIND_COUNT + 1];
    /* their bond orders (without bond_orders: the doubles and triples as one
       stick each) */
    md_render_mol_orders_t orders;
} md_render_mol_bonds_t;

/* Host side of a frame's bonds to be written, as md_render_mol_plan_t */
typedef struct md_render_mol_bonds_plan_t {
    uint64_t              size;
    md_render_mol_bonds_t layout;  /* addresses are offsets from 0                     */
    const void*           data;    /* [size] bytes (the sides' room not read)          */
} md_render_mol_bonds_plan_t;

/* The bonds of `state` (a frame of sys) where they are sys's changed by
   `delta`, with the chemistry `chem` of the region they reach
   (md_chem_perceive_delta; NULL or empty: the bonds formed as their flags
   say, the rest the system's). As md_gl's md_gl_mol_set_bond_orders: the
   region's bonds and rings are the frame's own, the system's rings with an
   atom in it are not drawn, nor those whose bond broke. The planes of the
   frame's double bonds and partners by `state`'s geometry (NULL: the
   reference's). `resident` as md_render_mol_plan's (the topology's): the
   frame's bonds with an atom that is not are left out. */
bool md_render_mol_bonds_plan(md_render_mol_bonds_plan_t* out, const struct md_system_t* sys, const md_bitset_t* resident,
                              const struct md_system_state_t* state, const struct md_bond_delta_t* delta,
                              const struct md_chem_delta_t* chem, md_temp_scope_t temp);

/* Uploads the plan into [base, base + plan->size) and writes the bonds'
   value. Bumps content[MD_RENDER_CONTENT_GEOMETRY] when `content` is given.
   The sides of its orders are the next update's (md_render_mol_update with
   it as atoms->bonds): update before drawing with it. */
bool md_render_mol_bonds_write(md_gpu_stream_t stream, md_render_mol_bonds_t* out, const md_render_mol_bonds_plan_t* plan,
                               md_gpu_addr_t base, uint64_t content[MD_RENDER_CONTENT_COUNT]);

/* =========================================================================
   Atoms: the caller's arrays
   ========================================================================= */

typedef struct md_render_mol_atoms_t {
    md_gpu_addr_t position;        /* float3, `stride` bytes apart; with page_table,
                                      the pool of the pages' slots                   */
    uint32_t      stride;          /* 0: 12                                           */
    uint32_t      velocity_stride; /* 0: 8                                            */
    md_gpu_addr_t velocity;        /* packed half3 per atom, optional (the same for
                                      update and emit: copied, or not); needs a
                                      per-frame block of topo.dynamic_size_velocity  */
    float         velocity_dt;     /* > 0, instead: the velocities derived by the
                                      update from the positions, each atom's
                                      displacement since the last update of this
                                      per-frame block at the minimum image of `cell`
                                      (a jump across the cell moves it by what is
                                      left), over velocity_dt (the time between the
                                      two, in frame.time's units). At rest after no
                                      update of this topology. The same for update
                                      and emit; a block of dynamic_size_velocity    */
    md_gpu_addr_t radius;          /* float per atom, optional: instead of the types'.
                                      With packed_points read where drawn (keep it
                                      while batches emitted with it are drawn)       */
    md_gpu_addr_t radius_table;    /* float per particle type [topo.type_count]: for
                                      MD_RENDER_MOL_UPDATE_RADII                      */
    md_render_paged_t visible;     /* set over atoms: globally shown, optional (flat,
                                      or in pages: md_render_paged_t)                */
    md_render_paged_t marks;       /* uint8 per atom, optional: md_render's marks (the
                                      selection, the highlight and its group's tag;
                                      md_render_marks_write)                         */
    float         cell[9];         /* the positions' periodic cell (without frames:
                                      theirs is used), md_render_mol_frame_cell's;
                                      the derived points take their atoms at the
                                      images nearest their first. All 0: none       */
    /* Pages (optional; the update's position and velocity): the caller's atoms
       in pages of 1 << page_shift, atom g of the table in slot page_table[g >>
       page_shift] of the pools, at (slot << page_shift | g & mask) there; the
       topology's atom i is the table's page_base + i. A page holding an atom
       the topology reads must be present (UINT32_MAX: not present). */
    /* The positions (and velocities) as read, in another frame: x' = M x + t, a
       velocity M v; row-major 3 x 4 (M's rows, t their fourth). For a
       resident copy of a template's batch: its block in the template's frame,
       its instance's transform kept. All 0: none */
    float         to_local[12];
    md_gpu_addr_t page_table;      /* uint per page; 0: none (position is flat)      */
    uint32_t      page_shift;      /* at most 24                                     */
    uint32_t      page_base;
    const struct md_render_mol_bonds_t* bonds;  /* the frame's bonds where they are
                                      not the system's (see Bonds of a frame); the
                                      same for update and emit. NULL: the system's  */

    /* Instead of position and velocity: frames resident on the GPU (see
       Frames below), combined by the update. In a periodic cell frames [0]
       and [2] of four are taken at the minimum image of [1], and [3] at that
       of [2]; of two, [1] at that of [0] (the cell of [1] of four, of [0] of
       two). md_render_mol_frame_weights writes the weights. */
    const struct md_render_mol_frames_t* frames;
    uint32_t      frame_count;     /* 1: frame_slot[0] as it is; 2 or 4: weighted     */
    uint32_t      frame_slot[4];
    float         frame_w[4];      /* position = sum of w[k] frame[k]                 */
    float         frame_dw[4];     /* velocity = sum of dw[k] frame[k]. All 0: at rest,
                                      no velocities (as without `velocity`); else
                                      needs a block of topo.dynamic_size_velocity    */
} md_render_mol_atoms_t;

/* The coordinates of a state into `dst` (num_atoms * 12 bytes): md_system_state_t
   stores them as packed float3 already, which is what md_render reads, so this
   is one upload and the GEOMETRY counter bump that goes with it. */
bool md_render_mol_upload_state(md_gpu_stream_t stream, md_gpu_addr_t dst, const struct md_system_state_t* state,
                                uint64_t content[MD_RENDER_CONTENT_COUNT]);

typedef uint32_t md_render_mol_update_flags_t;
enum {
    /* The small molecules regrouped into grid cells by the current positions:
       the tails of topo's atom_order and covalent bonds, and their cluster
       offsets. Nothing to do without small molecules. */
    MD_RENDER_MOL_UPDATE_REGROUP = 1u << 0,
    /* The radii per type changed: topo's radius per type copied from
       atoms->radius_table (what md_render reads when it draws: nothing per
       point changes). A radius per atom (atoms->radius) is read by every
       update, without the flag. */
    MD_RENDER_MOL_UPDATE_RADII   = 1u << 1,
    /* The positions jumped (a seek, another trajectory): the cartoon's
       orientation forgets the last update's (see below) and starts from the
       structure alone. */
    MD_RENDER_MOL_UPDATE_RESET_BACKBONE = 1u << 2,
    /* With velocity_dt: the positions jumped, the velocities derived are at
       rest this update (not the displacement from before the jump). */
    MD_RENDER_MOL_UPDATE_RESET_VELOCITY = 1u << 3,
};

/* A regroup reorders the topology: every per-frame block gathered from it
   before is stale (its copy in the old order) until it is updated again.
   One per-frame block per topology is the usual case. With atoms->frames
   the regroup belongs to md_render_mol_frame_upload, and REGROUP here
   fails.

   After positions, velocities or radii changed (and before the first draw):
   the copy that is drawn gathered into `dynamic` ([topo->dynamic_size]
   bytes, 16-byte aligned as md_gpu_malloc's are, caller-owned, kept for the
   batches emitted from it), after what
   the flags ask. GPU work only, no readback, ordered in `stream` like any
   other. Bumps content[MD_RENDER_CONTENT_GEOMETRY].

   With a protein backbone the update also orients it, as md_gl's cartoon
   does: the ribbon's axis at each CA is the binormal of the CA trace there
   (the CA virtual bond angle stays well below 180 degrees, so it does not
   vanish; the carbonyl, O - C, where it does), and whether each axis is
   turned against the one before is decided with hysteresis: kept from the
   last update until the angle under it passes 90 degrees by 40. Decided
   afresh every update, pairs near 90 degrees apart flip back and forth with
   thermal noise. The memory is in `dynamic`: keep one per-frame block per
   view of a trajectory, and reset it on a jump
   (MD_RENDER_MOL_UPDATE_RESET_BACKBONE).

   With a nucleic acid it also gives its band an axis per C4': across the
   curve and the way to the base (the point the band faces), so that its
   flat faces face the base. That side is the same all along a strand: no
   sign to decide, no memory. */
/* Atom indices (uint32, `count` at `atoms`) to their points in the copy as
   the last update grouped it (points: count uint32, the caller's), from the
   topology: no map of every atom is kept (the static points' runs, the
   small molecules' records). An atom without a point (not resident): 0.
   What md_render draws is points: the caller's lists of atoms (PAIRS)
   through this, after every update that regroups (the small molecules'
   points move; the others' never do) */
bool md_render_mol_points_of(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo,
                             md_gpu_addr_t atoms, md_gpu_addr_t points, uint32_t count);

/* The level of detail's colours: per point of it (topo->lod_point_count, uint32 RGBA8 at `out`, the caller's) the
   mean of its atoms' colours in atom_color, atom a's at a + atom_base (a template's molecule's: its attr_offset), rgb
   about in linear light, for md_render_mol_rep_t.lod_color. Each atom weighted as weigh_as draws it (spacefill its
   disc, licorice its sticks' halves and joint, ball and stick its ball and sticks' halves; NULL or another type:
   alike), so the far colour is the near one's mean. Again whenever the colours change (a point stands for up to
   thousands of atoms: one of theirs alone is no one's), or weigh_as's type or radii */
struct md_render_mol_rep_t;
bool md_render_mol_lod_colors(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo,
                              const md_render_paged_t* atom_color, uint32_t atom_base, const struct md_render_mol_rep_t* weigh_as,
                              md_gpu_addr_t out);

/* A frame's bonds' points (their lists of atoms' twins, what is drawn), as
   md_render_mol_points_of: the update writes those of the bonds it is given
   (md_render_mol_atoms_t.bonds); another frame's drawn with the same copy,
   through this after every update that regroups */
bool md_render_mol_bonds_points(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo,
                                const md_render_mol_bonds_t* bonds);

bool md_render_mol_update(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo,
                          md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                          md_render_mol_update_flags_t flags, uint64_t content[MD_RENDER_CONTENT_COUNT]);

/* The cartoon's profile: per control point (float4: md_render_spline_style_t
   .profile), from the secondary structure of its residue and its
   neighbours' and the scales of the coil, helix and sheet shapes. The
   shapes are md_gl's: half width and half thickness 0.2 and 0.2 (a coil is
   a tube), 1.2 and 0.2, 1.5 and 0.1 Angstrom times the scales; the
   structure's fractions (helix, sheet; coil the rest) are blended at the
   joints between residues (Catmull-Rom, as md_gl), and the profile is
   linear between joints. Into `out` (md_render_mol_cartoon_size bytes,
   caller-owned, kept for the batches emitted with it); GPU work. When the
   structure or the scales change, not per frame.
   secondary_structure: int32 per segment of sys->protein_backbone, its
   md_secondary_structure_t (as a state's MD_BACKBONE_SECONDARY_STRUCTURE_PATH
   holds it), in GPU memory; 0: all coil. Bumps
   content[MD_RENDER_CONTENT_GEOMETRY]. */
uint64_t md_render_mol_cartoon_size(const md_render_mol_topo_t* topo);
bool     md_render_mol_cartoon_profile(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo,
                                       md_gpu_addr_t out, md_gpu_addr_t secondary_structure, const float scale[3],
                                       uint64_t content[MD_RENDER_CONTENT_COUNT]);

/* =========================================================================
   Frames: a trajectory resident on the GPU, interpolated there
   ========================================================================= */

/* Instead of the caller's positions, the update can combine frames held in
   GPU memory: up to MD_RENDER_MOL_FRAME_SLOTS of them in one caller-owned
   block, each uploaded once and interpolated on the GPU for every step
   between them, with the velocities of the curve. What crosses the bus is
   one small frame per frame of the trajectory, nothing per step.

   A frame is quantized on the host: each axis to 16 bits over the bounds of
   the resident atoms, p = origin + q * scale, x, y and z per resident atom
   in increasing atom order, 6 bytes per atom. The step is the extent over
   65535: 0.01 A up to a 655 A system (the precision of an xtc at its
   default, so such a frame loses nothing the file had), 0.03 A at 2000 A;
   resident atoms that span less get a finer step. Atoms not resident are
   neither quantized nor uploaded.

   An upload reads the frame from the host (copied through the stream) or,
   better, from GPU memory: quantized by the host straight into
   MD_GPU_MEM_HOST_WRITE memory (on unified memory and with resizable BAR
   that is the transfer: nothing is copied), or written there by a GPU
   decoder. The upload reorders it into its slot; one gather of 6 bytes per
   atom.

   Resident frames are in the point order, so the update reads them in
   order: one coalesced pass, 6 bytes per frame and atom in, the copy out.
   A regroup reorders the points, so it happens at an upload, by the frame
   uploaded, and the frames already resident are reordered along (one pass
   over each). The usual pattern is a regroup with every new frame of the
   trajectory:

       md_render_mol_frames_t fr;
       md_gpu_addr_t fb = md_gpu_malloc(s, MD_GPU_MEM_DEVICE, md_render_mol_frames_size(&topo, 4)).gpu;
       md_render_mol_frames_init(&fr, &topo, fb, 4);
       md_gpu_mem_t up = md_gpu_malloc(s, MD_GPU_MEM_HOST_WRITE, md_render_mol_frame_size(&topo));
       ...
       md_render_mol_frame_quantize(&f, up.cpu, xyz, 0, n, cell, resident);   // host, any thread
       f.q_gpu = up.gpu;
       md_render_mol_frame_upload(kernels, s, &topo, dyn, &fr, slot, &f, MD_RENDER_MOL_UPDATE_REGROUP);
       ...
       atoms.frames = &fr;                                            // per step
       atoms.frame_count = 4;  atoms.frame_slot = { ... };            // the slots of frames i-1 .. i+2
       md_render_mol_frame_weights(atoms.frame_w, atoms.frame_dw, 4, t, dt, 0.5f);
       md_render_mol_update(kernels, s, &topo, dyn, &atoms, 0, content);

   Memory written for an upload must not be written again before the stream
   has passed the upload (two such buffers in turn, with a sync point each,
   let the host quantize the next frame meanwhile). Which slot holds which
   frame is the caller's business (a ring, a cache).

   The block: the frames, and for a regroup the old place of every small
   atom: slots * 6 bytes per resident atom, and 4 per resident atom of the
   small molecules. */

#define MD_RENDER_MOL_FRAME_SLOTS 4

/* A frame, as uploaded */
typedef struct md_render_mol_frame_t {
    float           origin[3];
    float           scale[3];      /* p = origin + q * scale, per axis               */
    float           cell[9];       /* columns a, b, c, with a along x and b in the
                                      xy plane (as md_unitcell_t, as every trajectory
                                      format has it; an upload refuses another); a
                                      zero column: not periodic along it            */
    const uint16_t* q;             /* x, y, z per resident atom, [3 * point_count],
                                      on the host                                    */
    md_gpu_addr_t   q_gpu;         /* or (when nonzero) in GPU memory: 4-byte aligned,
                                      md_render_mol_frame_size bytes                 */
} md_render_mol_frame_t;

/* The positions of the resident atoms among `count` (float3, `stride`
   bytes apart; 0: 12) into q (x, y, z per resident atom, in increasing atom
   order: [3 * topo.point_count]; written in order and never read, so it may
   be write-combined memory) over their bounds, and the frame of them (out->q
   = q). `resident`: the plan's set (NULL: all `count`). NaN goes to the
   origin. `cell` may be NULL (not periodic). */
void md_render_mol_frame_quantize(md_render_mol_frame_t* out, uint16_t* q, const float* xyz, uint32_t stride,
                                  uint32_t count, const float cell[9], const md_bitset_t* resident);

/* An md_unitcell_t as such columns: the periodic axes' (PBC flags) */
void md_render_mol_frame_cell(float out[9], const struct md_unitcell_t* cell);

/* Bytes of a frame in GPU memory (q_gpu): 6 per resident atom, in whole words */
uint64_t md_render_mol_frame_size(const md_render_mol_topo_t* topo);

/* The block's frames, in the point order of one topology. A plain value
   that uploads change: keep one per topology. */
typedef struct md_render_mol_frames_t {
    md_gpu_addr_t base;            /* the block; md_gpu_free(stream, base) frees it  */
    uint64_t      size;
    md_gpu_addr_t topology_base;   /* whose point order: topo.base, topo.topology_version, */
    uint64_t      topology_version;
    uint32_t      topology_instance; /* topo.instance                                  */
    uint32_t      slots;
    uint32_t      point_count;
    uint32_t      valid;           /* bit k: slot k holds a frame                    */
    uint32_t      periodic;        /* bit k: slot k's frame has a cell               */
    uint32_t      buffer[MD_RENDER_MOL_FRAME_SLOTS];   /* internal: each slot's buffer */
} md_render_mol_frames_t;

/* Bytes of a block of `slots` frames (1 .. MD_RENDER_MOL_FRAME_SLOTS) */
uint64_t md_render_mol_frames_size(const md_render_mol_topo_t* topo, uint32_t slots);

/* An empty block at `base` (md_render_mol_frames_size bytes, caller-owned) */
bool md_render_mol_frames_init(md_render_mol_frames_t* out, const md_render_mol_topo_t* topo, md_gpu_addr_t base, uint32_t slots);

/* `frame` into slot `slot`, replacing what it held. With
   MD_RENDER_MOL_UPDATE_REGROUP (other flags are ignored): the small
   molecules regrouped by this frame's positions, which needs `dynamic` (the
   regroup's scratch) and reorders the topology and the other resident
   frames along; then update before drawing. GPU work only, ordered in
   `stream`. A frame on the host is copied before this returns; one in GPU
   memory is read when the stream gets to it. */
bool md_render_mol_frame_upload(md_render_mol_ctx_t kernels, md_gpu_stream_t stream, const md_render_mol_topo_t* topo,
                                md_gpu_addr_t dynamic, md_render_mol_frames_t* frames, uint32_t slot,
                                const md_render_mol_frame_t* frame, md_render_mol_update_flags_t flags);

/* Weights of `frame_count` frames (1, 2 or 4) at t in [0, 1] between the two
   interpolated ([0] and [1] of two, [1] and [2] of four), and of their
   derivative over `dt`, the time from one frame to the next in md_render's
   frame.time units (0: no velocities). Four: a cardinal spline of tangent
   scale `tension` (0.5: Catmull-Rom), as md_util_cubic_spline_weights. */
void md_render_mol_frame_weights(float w[4], float dw[4], uint32_t frame_count, float t, float dt, float tension);

/* =========================================================================
   Representations
   ========================================================================= */

typedef enum md_render_mol_rep_type_t {
    MD_RENDER_MOL_REP_INVALID = 0,
    MD_RENDER_MOL_REP_SPACEFILL,
    MD_RENDER_MOL_REP_LICORICE,
    MD_RENDER_MOL_REP_BALL_AND_STICK,
    MD_RENDER_MOL_REP_BONDS,       /* sticks only, no atoms                          */
    MD_RENDER_MOL_REP_RIBBONS,     /* the protein backbone as a flat ribbon          */
    MD_RENDER_MOL_REP_CARTOON,     /* the protein backbone (see the update and
                                      md_render_mol_cartoon_profile), the nucleic
                                      acids                                          */
    MD_RENDER_MOL_REP_PAIRS,       /* sticks between the atoms of the caller's pairs
                                      (`pairs`) alone, no atoms                      */
} md_render_mol_rep_type_t;

typedef struct md_render_mol_rep_t {
    /* Stable identity, < 2^56: the batches it emits get keys (key << 8) | part */
    uint64_t                 key;
    md_render_mol_rep_type_t type;
    union {
        /* lod: {start, end} in pixels per Angstrom (as the fade's bands),
           across which the atoms (those not of small molecules) hand over
           to the first level of the topology's spheres (its level of
           detail), each sphere whole, by THIN; level j + 1's to level j +
           2's across the band times 4^(-1/3) j + 1 times (each level's
           spheres about 4^(1/3) the radius of the last's). Their colour, visibility,
           selection and pick their atom's (MD_RENDER_MOL_HIT_RESIDUE).
           {0, 0}: atoms throughout. The representation's own fade goes on:
           its `in` on the atoms, its `out` on the spheres of every level
           that stand in for no coarser ones, THIN only. */
        struct { float radius_scale; float lod[2]; } spacefill;
        /* lod as spacefill's: the atoms and the sticks (each end by its
           atom's residue's sphere) hand over to the topology's spheres,
           whole, drawn as Gaussian splats (md_render_sphere_style_t.splat:
           their opacity what the sticks cover); the small molecules' atoms
           throughout, their sticks thinning out alone. {0, 0}: none.
           lod_far: the band across which the first level hands over to the
           second, each next level's stepped from it (a splat stays fine
           while it is a few pixels across, farther than the sticks); {0, 0}:
           stepped from lod, as spacefill's */
        struct { float radius; float lod[2]; float lod_far[2]; } licorice;
        struct { float ball_scale; float stick_radius; float lod[2]; float lod_far[2]; } ball_and_stick;
        struct { float radius; } bonds;
        struct { float radius; } pairs;
        /* md_gl's: a ribbon along the protein backbone, oriented as the
           cartoon (the update's axes), of half width and half thickness (the
           edges rounded: a stadium); 0: md_gl's, 1 and 0.1 */
        struct { float half_width; float half_thickness; } ribbons;
        /* profile: md_render_mol_cartoon_profile's output; 0: the round
           tube throughout (no secondary structure to show: Molecular
           Nodes' tube, a sphere of tube_radius swept along the backbone;
           0: 1.5 A). tube: {start, end} in pixels per Angstrom, nearer
           than lod, across which a profiled backbone hands over to that
           tube, by THIN (its structure no longer readable); {0, 0}: none.
           A nucleic acid's band is 2 (1.6 + band_radius) wide and 2
           band_radius thick; ring_radius rounds the rings and is
           that of the sticks (half their thickness). Across `tube` a
           nucleotide's rings and stick hand over to its rod (rod_count) of
           rod_radius (0: 1 A), whole, by THIN, and the band to a round tube
           of tube_radius, as the protein's. 0: md_gl's, 0.25 and
           0.2. ring_plate: the rings' plate within their rims, a fraction
           of ring_radius (md_render_polygon_style_t plate; 1: flat); 0:
           viamd's, 0.6, a dish. lipid_scale: the lipids' spheres and
           tubes thicker by it (0: 1); split_heads: a head that splits at its
           phosphate as a sphere for each part, not one. lod: {start, end}
           in pixels per Angstrom (as the fade's bands), across which the
           lipids' round tubes hand over to a sphere at each of their control
           points (twice the tube's radius, the gaps between them under a
           pixel there), each part whole, by THIN: tubes are the costliest
           thing at a few pixels, spheres the cheapest (the protein backbone
           does not: its tube goes on to lod_coarse). {0, 0}:
           tubes throughout. The representation's own `in` stays on the tubes, its
           `out` goes to the spheres. lod_coarse: {start, end}, farther,
           across which all of the cartoon hands over to the topology's
           level of detail (spacefill's spheres, each level's band the one
           before's times 4^(-1/3); their colours rep's lod_color), by THIN: the
           cartoon's far fallback. {0, 0}: none; not with a fade `out` of the
           representation's own */
        struct {
            md_gpu_addr_t profile;
            float band_radius, ring_radius, ring_plate;
            float lipid_scale;
            bool  split_heads;
            float lod[2];
            float lod_coarse[2];
            float tube[2];
            float tube_radius;
            float rod_radius;
        } cartoon;
    } params;

    /* Which bond kinds the sticks draw: MD_RENDER_MOL_BONDS(...) mask.
       0 takes the type's default (covalent and coordinate; BONDS: all).
       bond_style: theirs, MD_RENDER_MOL_BOND_KIND_COUNT entries, read by
       emit; NULL: md_render_mol_bond_styles. */
    uint32_t                          bond_kinds;
    const md_render_mol_bond_style_t* bond_style;

    /* PAIRS: the caller's pairs of atoms, sticks as the bonds are, in
       params.pairs.radius, kinds (bond_kinds) and styles, without bond
       orders. In the caller's memory: the pairs' points, uint32, two per
       pair (md_render_mol_points_of of its atom indices, again after every
       update that regroups), those of bond kind k (MD_RENDER_MOL_BOND_KIND)
       at pair_offset[k] .. pair_offset[k + 1] (MD_RENDER_MOL_BOND_KIND_COUNT
       + 1 entries, read by emit). Through the per-frame block's points:
       their velocities, and the atoms' colours, visibility and marks. The
       atoms must be resident (md_render_mol_plan): one that is not stands at
       point 0. pair_id: uint32 per pair, optional, what a pick of it reports
       (MD_RENDER_MOL_HIT_PAIR); 0: its index within its kind. */
    md_gpu_addr_t                     pair_points;
    md_gpu_addr_t                     pair_id;
    const uint32_t*                   pair_offset;

    /* Dashed lines over the breaks of the chains (md_gl's chain gaps):
       CARTOON from end to end of the cartoon, 0.14 (0.7 of the coil at a
       scale of 1; the profile's scales do not reach it), RIBBONS 1.4 times
       their half thickness, their colours blended; LICORICE, BALL_AND_STICK and BONDS between the atoms a link
       would join, half the sticks' radius, from where they leave the
       spheres. Dashes and gaps 4 times the radius: longer than a bond's. */
    bool                     chain_gaps;

    /* LICORICE and BALL_AND_STICK: the double and triple bonds as two and
       three thinner sticks in place of the stick (md_gl's bond orders),
       within the stick (licorice) or 1.3 times it (ball and stick). A
       double's lie in the plane of its sp2 centres as planar as the frame
       has them, and turn to face the view where they give none (O=O, the
       C=O of CO2); a triple's face the view. An aromatic ring gets a
       circle inside it (md_render's polygon circles), a third of the stick
       thick, 1.9 times the envelope inside its bonds, solid, or dashed in a
       fused aromatic system (naphthalene, indole, a purine), whose sextets
       are not the rings' own; its bonds keep their sticks. A delocalized
       bond (and an aromatic one no circle covers) keeps its stick and gets a
       thin dashed partner beside it towards its group, an inner outline
       of the group. */
    bool                     bond_orders;

    /* Colour of atoms and sticks. COLOR_POINTS reads `color` (uint32 RGBA8
       per atom), COLOR_PALETTE reads `palette_index` (uint16 per atom). */
    md_render_color_t        color;
    md_render_paged_t        atom_color;          /* flat, or in pages (md_render_paged_t) */
    md_gpu_addr_t            lod_color;           /* COLOR_POINTS: spacefill's level of detail's colours, uint32
                                                     RGBA8 per lod point (md_render_mol_lod_colors, from atom_color
                                                     whenever it changes); 0: each point its first atom's */
    md_render_paged_t        atom_palette_index;

    md_render_paged_t        visible;          /* the representation's filter, a set over atoms (flat or in pages) */

    const float*             transform;        /* as md_render_batch_t: copied by md_render_view_draw */
    uint32_t                 transform_count;
    md_gpu_addr_t            transform_gpu;     /* as md_render_batch_t: on the device, instead of transform */
    md_gpu_addr_t            transform_gpu_prev;
    const float*             copy;             /* as md_render_batch_t: the copies of the whole it is drawn in */
    uint32_t                 copy_count;

    /* Fading with distance, on every batch it emits (md_render_fade_t;
       scales in pixels per Angstrom). The atom representations thin, keyed by
       atom: licorice thinning out across {2.5, 1.25} (a 0.2 A stick a pixel
       wide, then half) and a stand-in thinning in across the same band draw
       each atom once through it. Its key is not read: keys are the
       topology's (spacefill's residues). */
    md_render_fade_t         fade;
} md_render_mol_rep_t;

/* What emit writes, as the low byte of batch keys */
enum {
    MD_RENDER_MOL_PART_ATOMS    = 0,
    MD_RENDER_MOL_PART_BONDS    = 1,    /* + MD_RENDER_MOL_BOND_KIND */
    MD_RENDER_MOL_PART_BACKBONE = 16,   /* the cartoon: the protein's */
    MD_RENDER_MOL_PART_NUCLEIC  = 17,   /* the nucleic acids' band */
    MD_RENDER_MOL_PART_RINGS    = 18,   /* + corners - 3: their rings */
    MD_RENDER_MOL_PART_STICKS   = MD_RENDER_MOL_PART_RINGS + MD_RENDER_MOL_RING_SIZES,   /* sugar to base */
    MD_RENDER_MOL_PART_GAPS,            /* the gaps of the chains */
    MD_RENDER_MOL_PART_DOUBLE,          /* + 0, 1: the sticks of the double bonds */
    MD_RENDER_MOL_PART_TRIPLE = MD_RENDER_MOL_PART_DOUBLE + 2,  /* + 0, 1, 2: of the triple bonds */
    MD_RENDER_MOL_PART_AROMATIC = MD_RENDER_MOL_PART_TRIPLE + 3, /* + 2 (corners - 3) + dashed: the circles */
    MD_RENDER_MOL_PART_PARTNER  = MD_RENDER_MOL_PART_AROMATIC + 2 * MD_RENDER_MOL_RING_SIZES,  /* the partners */
    MD_RENDER_MOL_PART_LIPID_SPHERES,                           /* + 0 always, 1 the split heads' variant */
    MD_RENDER_MOL_PART_LIPID_TUBES = MD_RENDER_MOL_PART_LIPID_SPHERES + 2,  /* + 0 chains, 1 ring systems, 2 slabs */
    MD_RENDER_MOL_PART_SMALL_ATOMS = MD_RENDER_MOL_PART_LIPID_TUBES + 3,
                                        /* spacefill's atoms of small molecules, apart with a level of detail */     /* spacefill's atoms of small molecules, apart with residues */
    MD_RENDER_MOL_PART_PAIRS,           /* + MD_RENDER_MOL_BOND_KIND: the caller's pairs, the frame's own bonds */
    MD_RENDER_MOL_PART_FRAME_ORDERS = MD_RENDER_MOL_PART_PAIRS + MD_RENDER_MOL_BOND_KIND_COUNT,
                                        /* + (part - MD_RENDER_MOL_PART_DOUBLE) for DOUBLE to PARTNER:
                                           the orders of the frame's own bonds (md_render_mol_bonds_t) */
    MD_RENDER_MOL_PART_FRAME_SINGLE = MD_RENDER_MOL_PART_FRAME_ORDERS + MD_RENDER_MOL_PART_PARTNER + 1 - MD_RENDER_MOL_PART_DOUBLE,
                                        /* without bond_orders, its doubles and triples as one stick */
    MD_RENDER_MOL_PART_LOD,             /* + 2 level + 1 for those standing in for no coarser: spacefill's
                                           level of detail (MD_RENDER_MOL_LOD_LEVELS) */
    MD_RENDER_MOL_PART_LIPID_FAR = MD_RENDER_MOL_PART_LOD + 2 * MD_RENDER_MOL_LOD_LEVELS,
                                        /* + 0 chains, 1 ring systems: the lipid tubes' spheres past the
                                           cartoon's lod band */
    MD_RENDER_MOL_PART_BACKBONE_TUBE = MD_RENDER_MOL_PART_LIPID_FAR + 2,
                                        /* the protein backbone's round tube past the cartoon's tube band */
    MD_RENDER_MOL_PART_NUCLEIC_RODS,    /* the nucleotides' rods past the cartoon's tube band */
    MD_RENDER_MOL_PART_NUCLEIC_TUBE,    /* the nucleic band's round tube past the cartoon's tube band */
    /* | a capsule part: its second halves across the periodic boundary (in a
       periodic cell every capsule part but the gaps is between the points'
       nearest images, drawn whole or in halves by two batches: the part
       itself, half 0, and part | MD_RENDER_MOL_PART_HALF, half 1; see
       md_render_capsule_style_t.cell). Picked as the part itself. */
    MD_RENDER_MOL_PART_HALF = 0x80,
};

/* Appends the batches that draw `rep` to out[0 .. cap). Returns how many it
   needs, which may exceed cap (then nothing past cap is written). Host only,
   no GPU work. 0 for an invalid representation (logged). With a periodic
   cell (atoms->cell, or the resident frames'), its capsules but the chains'
   gaps between the points' nearest images in the update's copy of the cell:
   each of their batches followed, after all of them, by its twin of the
   second halves (MD_RENDER_MOL_PART_HALF). */
/* The runs of the small molecules' bonds (md_render_runs_t): the covalent
   bonds' from runs.first on (topo->bond_kind_offset[covalent] being 0), a
   run per small molecule, its kind's bonds; count 0 without them. A
   record's x is its molecule's first atom, its z's bit 31 set where it has
   mixed bonds. What emit gives md_render; for a reader of the block. */
md_render_runs_t md_render_mol_bond_runs(const md_render_mol_topo_t* topo);

/* The runs of the derived points (md_render_point_runs_t): the points from
   point_count on, their atoms (no types: their w is a radius) */
md_render_point_runs_t md_render_mol_derived_runs(const md_render_mol_topo_t* topo);

/* The runs of the small molecules' points (md_render_point_runs_t): the
   points from point_count - small_atom_count on, a run per small molecule,
   its kind's atoms (their atoms and types); count 0 without them */
md_render_point_runs_t md_render_mol_point_runs(const md_render_mol_topo_t* topo);

uint32_t md_render_mol_emit(const md_render_mol_topo_t* topo, md_gpu_addr_t dynamic, const md_render_mol_atoms_t* atoms,
                            const md_render_mol_rep_t* rep, md_render_batch_t* out, uint32_t cap);

/* =========================================================================
   Picking, in molecular terms
   ========================================================================= */

typedef enum md_render_mol_hit_kind_t {
    MD_RENDER_MOL_HIT_NONE = 0,
    MD_RENDER_MOL_HIT_ATOM,
    MD_RENDER_MOL_HIT_BOND,
    MD_RENDER_MOL_HIT_BACKBONE,    /* a residue's part of the cartoon               */
    MD_RENDER_MOL_HIT_NUCLEOTIDE,  /* a nucleotide's: its part of the band, a ring,
                                      its stick                                      */
    MD_RENDER_MOL_HIT_CHAIN_GAP,   /* the gap over a break of a chain                */
    MD_RENDER_MOL_HIT_RING,        /* the circle of an aromatic ring (a frame's own:
                                      `ring` its id)                                 */
    MD_RENDER_MOL_HIT_LIPID,       /* a lipid's sphere or tube: atom, the one its
                                      point stands for (a head's heaviest, a tail's
                                      spine atom)                                     */
    MD_RENDER_MOL_HIT_RESIDUE,     /* a sphere of spacefill's level of detail: the
                                      residue of its first atom, and the atom it
                                      stands for (of none: HIT_ATOM, that atom)      */
    MD_RENDER_MOL_HIT_PAIR,        /* a stick of PAIRS: `bond` its pair_id (or its
                                      index within its kind); a frame's own bond
                                      (md_render_mol_bonds_t), its stick, multiple
                                      sticks or partner: `bond` its id             */
} md_render_mol_hit_kind_t;

typedef struct md_render_mol_hit_t {
    md_render_mol_hit_kind_t kind;
    uint64_t rep_key;              /* the representation's key                        */
    uint32_t instance;
    uint32_t atom;                 /* the atom, the bond's atom nearer the hit, the
                                      residue's CA, the nucleotide's C4' (band) or
                                      its ring's or stick's atom nearest the hit, the
                                      gap's end nearer the hit, the ring's atom
                                      nearest the hit                                */
    uint32_t bond;                 /* index in sys->bond (PAIR: the pair's id);
                                      UINT32_MAX for others                          */
    uint32_t segment;              /* index in sys->protein_backbone.segment of a
                                      BACKBONE hit, in sys->nucleic_backbone.segment
                                      of a NUCLEOTIDE hit; UINT32_MAX for others      */
    uint32_t residue;              /* index in sys->residue of a RESIDUE hit, of the
                                      residue before the break of a CHAIN_GAP hit;
                                      UINT32_MAX for others                          */
    uint32_t ring;                 /* index in sys->ring of a RING hit; UINT32_MAX for
                                      others                                         */
    float    position[3];
} md_render_mol_hit_t;

/* A pick from a frame whose batches came from md_render_mol_emit. False for a
   pick of anything else (keys whose part it did not emit). */
bool md_render_mol_decode_pick(const md_render_pick_t* pick, md_render_mol_hit_t* out_hit);

/* The points [first, first + count) of the copy in a host copy of the
   per-frame block (its first dynamic_size bytes) as float4 each, (x, y, z,
   w: its type or radius bits; packed, the level of detail's radius alone, 0
   for the others), into out: decoded where packed_points. err
   (optional, count floats): each point's bound of the packing's error, the
   distance to where it was written (0 unpacked) */
void md_render_mol_read_points(const md_render_mol_topo_t* topo, const void* block, uint32_t first, uint32_t count, float* out, float* err);

/* Their velocities likewise, from a host copy of a block with them (its first
   dynamic_size_velocity bytes), float3 each into out: half3, or packed 10
   bits an axis in their block's velocity box; err (optional): each one's
   bound of the packing's error (0 unpacked: the halves exact) */
void md_render_mol_read_velocities(const md_render_mol_topo_t* topo, const void* block, uint32_t first, uint32_t count, float* out, float* err);

#ifdef __cplusplus
}
#endif

#endif /* MD_RENDER_MOL_H */
