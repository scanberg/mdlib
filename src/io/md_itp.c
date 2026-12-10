#include <md_itp.h>
#include <md_io.h>

#include <md_system.h>
#include <md_infer.h>
#include <md_element.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_log.h>
#include <core/md_file.h>
#include <core/md_path.h>
#include <core/md_parse.h>
#include <core/md_str.h>
#include <core/md_writer.h>
#include <core/md_unit.h>

#include <stdlib.h>
#include <math.h>

#define ITP_MAX_INCLUDE_DEPTH 16
#define ITP_MAX_COND_DEPTH    64
#define ITP_MAX_TOKENS        32

typedef enum {
    SECTION_NONE = 0,
    SECTION_IGNORE,
    SECTION_ATOMTYPES,
    SECTION_MOLECULETYPE,
    SECTION_ATOMS,
    SECTION_BONDS,          // [ bonds ]: ai aj funct ... (funct 6, 9, 10: elastic)
    SECTION_CONSTRAINTS,    // [ constraints ]: ai aj funct ... (funct 2: elastic)
    SECTION_SETTLES,        // ow funct doh dhh -> ow-(ow+1), ow-(ow+2)
    SECTION_VSITE,          // site ai ... -> site-ai
    SECTION_VSITEN,         // site funct ai ... -> site-ai
    SECTION_MOLECULES,
    SECTION_SYSTEM,
} section_t;

typedef struct {
    md_itp_data_t*  data;
    md_allocator_i* alloc;
    md_allocator_i* temp;

    md_str_t* defines;         // md_array, temp
    md_str_t* define_values;   // md_array, temp: what each define stands for ("#define NL_CHARGE -0.66"), empty for none

    // Conditional stack. value: what the #ifdef/#ifndef tested. parent: whether the enclosing block was active.
    bool cond_value [ITP_MAX_COND_DEPTH];
    bool cond_else  [ITP_MAX_COND_DEPTH];
    bool cond_parent[ITP_MAX_COND_DEPTH];
    int  cond_depth;

    section_t section;
    int64_t   mol;          // Current moleculetype, -1 when none (or after [ intermolecular_interactions ])
    int       include_depth;
    bool      error;
} itp_parser_t;

static bool parser_active(const itp_parser_t* p) {
    if (p->cond_depth == 0) return true;
    const int d = p->cond_depth - 1;
    return p->cond_parent[d] && (p->cond_else[d] ? !p->cond_value[d] : p->cond_value[d]);
}

static bool is_defined(const itp_parser_t* p, md_str_t name) {
    for (size_t i = 0; i < md_array_size(p->defines); ++i) {
        if (md_str_eq(p->defines[i], name)) return true;
    }
    return false;
}

// A number of an [ atoms ] line, which may be a macro that stands for one ("NL_CHARGE"), as grompp substitutes them
static bool itp_number(float* out, const itp_parser_t* p, md_str_t tok) {
    if (md_parse_is_float(tok)) {
        *out = (float)md_parse_float(tok);
        return true;
    }
    for (size_t i = 0; i < md_array_size(p->defines); ++i) {
        if (md_str_eq(p->defines[i], tok)) {
            const md_str_t v = p->define_values[i];
            if (!md_parse_is_float(v)) return false;
            *out = (float)md_parse_float(v);
            return true;
        }
    }
    return false;
}

static section_t section_from_name(md_str_t name) {
    static const struct { const char* name; section_t section; } table[] = {
        {"atomtypes",       SECTION_ATOMTYPES},
        {"moleculetype",    SECTION_MOLECULETYPE},
        {"atoms",           SECTION_ATOMS},
        {"bonds",           SECTION_BONDS},
        {"constraints",     SECTION_CONSTRAINTS},
        {"settles",         SECTION_SETTLES},
        {"virtual_sites1",  SECTION_VSITE},
        {"virtual_sites2",  SECTION_VSITE},
        {"virtual_sites3",  SECTION_VSITE},
        {"virtual_sites4",  SECTION_VSITE},
        {"dummies2",        SECTION_VSITE},
        {"dummies3",        SECTION_VSITE},
        {"dummies4",        SECTION_VSITE},
        {"virtual_sitesn",  SECTION_VSITEN},
        {"dummiesn",        SECTION_VSITEN},
        {"molecules",       SECTION_MOLECULES},
        {"system",          SECTION_SYSTEM},
    };
    for (size_t i = 0; i < MD_COUNTOF(table); ++i) {
        if (md_str_eq_cstr_ignore_case(name, table[i].name)) return table[i].section;
    }
    return SECTION_IGNORE;
}

static md_itp_moleculetype_t* current_mol(itp_parser_t* p) {
    if (p->mol < 0) return NULL;
    return &p->data->moleculetypes[p->mol];
}

static void add_local_pair(itp_parser_t* p, int64_t a1, int64_t b1, bool elastic) {
    md_itp_moleculetype_t* mol = current_mol(p);
    if (!mol) return;
    const int64_t n = (int64_t)md_array_size(mol->atoms);
    if (a1 < 1 || b1 < 1 || a1 > n || b1 > n || a1 == b1) {
        MD_LOG_INFO("itp: skipping connection %lld-%lld outside of moleculetype '" MD_STR_FMT "' (%lld atoms)", (long long)a1, (long long)b1, MD_STR_ARG(mol->name), (long long)n);
        return;
    }
    md_atom_pair_t pair = {{ (md_atom_idx_t)(MD_MIN(a1, b1) - 1), (md_atom_idx_t)(MD_MAX(a1, b1) - 1) }};
    if (elastic) {
        md_array_push(mol->elastic_bonds, pair, p->alloc);
    } else {
        md_array_push(mol->bonds, pair, p->alloc);
    }
}

static void add_local_bond(itp_parser_t* p, int64_t a1, int64_t b1) {
    add_local_pair(p, a1, b1, false);
}

// The function types which make no connection, which GROMACS does not count as chemical bonds: harmonic potentials
// (bond type 6), tabulated bonds without exclusions (9), restraint potentials (10), constraints without a connection
// (constraint type 2). An elastic network is written as harmonic potentials as often as not.
static bool itp_elastic_funct(section_t section, int64_t funct) {
    if (section == SECTION_CONSTRAINTS) return funct == 2;
    return funct == 6 || funct == 9 || funct == 10;
}

static bool parse_i64(int64_t* out, md_str_t tok) {
    if (!md_parse_is_int(tok)) return false;
    *out = md_parse_int(tok);
    return true;
}

static float parse_f32(md_str_t tok) {
    return (float)md_parse_float(tok);
}

static void parse_data_line(itp_parser_t* p, md_str_t line) {
    md_str_t tok[ITP_MAX_TOKENS];
    md_str_t rest = line;
    const size_t num_tok = md_parse_next_tokens(tok, MD_COUNTOF(tok), &rest);
    if (num_tok == 0) return;

    switch (p->section) {
    case SECTION_ATOMTYPES: {
        // Column layouts differ between force fields:
        //   name mass charge ptype ...
        //   name at.num mass charge ptype ...
        //   name bond_type at.num mass charge ptype ...
        // The particle type (A, S, V, D, B) is the anchor; mass and charge precede it.
        size_t pt = 0;
        for (size_t i = 3; i < num_tok; ++i) {
            if (tok[i].len == 1 && (tok[i].ptr[0] == 'A' || tok[i].ptr[0] == 'S' || tok[i].ptr[0] == 'V' || tok[i].ptr[0] == 'D' || tok[i].ptr[0] == 'B')) {
                pt = i;
                break;
            }
        }
        if (pt == 0 || !md_parse_is_float(tok[pt - 1]) || !md_parse_is_float(tok[pt - 2])) {
            MD_LOG_INFO("itp: could not interpret atomtype line '" MD_STR_FMT "'", MD_STR_ARG(line));
            return;
        }
        md_itp_atomtype_t type = {
            .name   = md_alloc_str(p->alloc, tok[0]),
            .atomic_number = -1,
            .mass   = parse_f32(tok[pt - 2]),
            .charge = parse_f32(tok[pt - 1]),
        };
        if (pt >= 4 && md_parse_is_int(tok[pt - 3])) {
            type.atomic_number = (int32_t)md_parse_int(tok[pt - 3]);
        }
        md_array_push(p->data->atomtypes, type, p->alloc);
        break;
    }
    case SECTION_MOLECULETYPE: {
        md_itp_moleculetype_t mol = {
            .name   = md_alloc_str(p->alloc, tok[0]),
            .nrexcl = num_tok > 1 ? (int32_t)md_parse_int(tok[1]) : 0,
        };
        md_array_push(p->data->moleculetypes, mol, p->alloc);
        p->mol = (int64_t)md_array_size(p->data->moleculetypes) - 1;
        // A moleculetype has exactly one line, what follows belongs to its subsections
        p->section = SECTION_IGNORE;
        break;
    }
    case SECTION_ATOMS: {
        md_itp_moleculetype_t* mol = current_mol(p);
        if (!mol) return;
        int64_t nr = 0;
        if (num_tok < 5 || !parse_i64(&nr, tok[0])) {
            MD_LOG_INFO("itp: could not interpret atom line '" MD_STR_FMT "'", MD_STR_ARG(line));
            return;
        }
        if (nr != (int64_t)md_array_size(mol->atoms) + 1) {
            MD_LOG_ERROR("itp: atoms of moleculetype '" MD_STR_FMT "' are not numbered consecutively (got %lld, expected %zu)", MD_STR_ARG(mol->name), (long long)nr, md_array_size(mol->atoms) + 1);
            p->error = true;
            return;
        }
        md_itp_atom_t atom = {
            .type     = md_alloc_str(p->alloc, tok[1]),
            .res_nr   = (int32_t)md_parse_int(tok[2]),
            .res_name = md_alloc_str(p->alloc, tok[3]),
            .name     = md_alloc_str(p->alloc, tok[4]),
        };
        if (num_tok > 6 && itp_number(&atom.charge, p, tok[6])) {
            atom.has_charge = true;
        }
        if (num_tok > 7 && itp_number(&atom.mass, p, tok[7])) {
            atom.has_mass = true;
        }
        md_array_push(mol->atoms, atom, p->alloc);
        break;
    }
    case SECTION_BONDS:
    case SECTION_CONSTRAINTS: {
        int64_t a, b, funct = 1;
        if (num_tok >= 2 && parse_i64(&a, tok[0]) && parse_i64(&b, tok[1])) {
            if (num_tok >= 3 && !parse_i64(&funct, tok[2])) funct = 1;
            add_local_pair(p, a, b, itp_elastic_funct(p->section, funct));
        }
        break;
    }
    case SECTION_SETTLES: {
        int64_t o;
        if (parse_i64(&o, tok[0])) {
            add_local_bond(p, o, o + 1);
            add_local_bond(p, o, o + 2);
        }
        break;
    }
    case SECTION_VSITE: {
        int64_t s, a;
        if (num_tok >= 2 && parse_i64(&s, tok[0]) && parse_i64(&a, tok[1])) {
            add_local_bond(p, s, a);
        }
        break;
    }
    case SECTION_VSITEN: {
        int64_t s, a;
        if (num_tok >= 3 && parse_i64(&s, tok[0]) && parse_i64(&a, tok[2])) {
            add_local_bond(p, s, a);
        }
        break;
    }
    case SECTION_MOLECULES: {
        int64_t count = 0;
        if (num_tok >= 2 && parse_i64(&count, tok[1])) {
            md_itp_molecules_t entry = { .name = md_alloc_str(p->alloc, tok[0]), .count = (int32_t)count };
            md_array_push(p->data->molecules, entry, p->alloc);
        }
        break;
    }
    case SECTION_SYSTEM:
        if (md_str_empty(p->data->system_name)) {
            p->data->system_name = md_alloc_str(p->alloc, line);
        }
        break;
    default:
        break;
    }
}

static bool parse_text(itp_parser_t* p, md_str_t text, md_str_t folder);

static void parse_include(itp_parser_t* p, md_str_t arg, md_str_t folder) {
    arg = md_str_trim(arg);
    if (arg.len < 2) return;
    const char open = arg.ptr[0];
    const char close = open == '"' ? '"' : (open == '<' ? '>' : 0);
    if (!close) {
        MD_LOG_INFO("itp: malformed #include '" MD_STR_FMT "'", MD_STR_ARG(arg));
        return;
    }
    size_t end = 0;
    md_str_t inner = md_str_substr(arg, 1, SIZE_MAX);
    if ((end = md_str_find_char(inner, close)) == MD_STR_NPOS) {
        MD_LOG_INFO("itp: malformed #include '" MD_STR_FMT "'", MD_STR_ARG(arg));
        return;
    }
    md_str_t file = md_str_substr(inner, 0, end);

    if (p->include_depth >= ITP_MAX_INCLUDE_DEPTH) {
        MD_LOG_ERROR("itp: #include nested deeper than %d, skipping '" MD_STR_FMT "'", ITP_MAX_INCLUDE_DEPTH, MD_STR_ARG(file));
        return;
    }

    md_str_writer_t sb = md_str_writer_create(p->temp);
    md_str_t resolved = {0};
    if (md_path_is_absolute(file)) {
        if (md_path_is_valid(file)) resolved = file;
    } else {
        if (!md_str_empty(folder)) {
            md_str_writer_push_str(&sb, folder);
            md_str_writer_push_str(&sb, file);
            md_str_t cand = md_str_writer_to_str(&sb);
            if (md_path_is_valid(cand)) resolved = cand;
        } else if (md_path_is_valid(file)) {
            // A topology named without a folder (topol.top): the included file is beside it, in the working directory
            resolved = file;
        }
        const char* gmxlib = getenv("GMXLIB");
        if (md_str_empty(resolved) && gmxlib) {
            md_str_writer_reset(&sb);
            md_str_writer_push_cstr(&sb, gmxlib);
            md_str_writer_push_char(&sb, '/');
            md_str_writer_push_str(&sb, file);
            md_str_t cand = md_str_writer_to_str(&sb);
            if (md_path_is_valid(cand)) resolved = cand;
        }
    }

    if (md_str_empty(resolved)) {
        // Common in a .top: the force field lives in the GROMACS share folder. Its atomtypes are only a
        // fallback for masses and charges, so this is worth a note and not a failure.
        MD_LOG_INFO("itp: could not resolve #include '" MD_STR_FMT "', skipping it", MD_STR_ARG(file));
        return;
    }

    md_str_t text = md_load_textfile(resolved, p->temp);
    if (md_str_empty(text)) {
        MD_LOG_INFO("itp: #include '" MD_STR_FMT "' is empty or unreadable", MD_STR_ARG(resolved));
        return;
    }
    md_str_t sub_folder = md_path_folder(resolved);
    // The included file's sections do not leak into the including one's position, but its current
    // moleculetype does: a molecule .itp is commonly followed by position restraints in the parent.
    p->include_depth += 1;
    parse_text(p, text, md_alloc_str(p->temp, sub_folder));
    p->include_depth -= 1;
}

static void parse_directive(itp_parser_t* p, md_str_t line, md_str_t folder) {
    md_str_t rest = md_str_trim(md_str_substr(line, 1, SIZE_MAX));
    md_str_t word = {0};
    md_str_t args = rest;
    md_parse_next_token(&word, &args);
    md_str_t arg0 = {0};
    {
        md_str_t tmp = args;
        md_parse_next_token(&arg0, &tmp);
    }

    if (md_str_eq_cstr(word, "ifdef") || md_str_eq_cstr(word, "ifndef")) {
        if (p->cond_depth >= ITP_MAX_COND_DEPTH) {
            MD_LOG_ERROR("itp: conditionals nested deeper than %d", ITP_MAX_COND_DEPTH);
            p->error = true;
            return;
        }
        const bool defined = is_defined(p, arg0);
        const int d = p->cond_depth;
        p->cond_parent[d] = parser_active(p);
        p->cond_value[d]  = md_str_eq_cstr(word, "ifdef") ? defined : !defined;
        p->cond_else[d]   = false;
        p->cond_depth += 1;
    } else if (md_str_eq_cstr(word, "else")) {
        if (p->cond_depth == 0) {
            MD_LOG_ERROR("itp: #else without #ifdef");
            p->error = true;
            return;
        }
        p->cond_else[p->cond_depth - 1] = true;
    } else if (md_str_eq_cstr(word, "endif")) {
        if (p->cond_depth == 0) {
            MD_LOG_ERROR("itp: #endif without #ifdef");
            p->error = true;
            return;
        }
        p->cond_depth -= 1;
    } else if (!parser_active(p)) {
        return;
    } else if (md_str_eq_cstr(word, "define")) {
        if (!md_str_empty(arg0) && !is_defined(p, arg0)) {
            md_str_t value = args;
            md_parse_next_token(&(md_str_t){0}, &value);
            md_array_push(p->defines, md_alloc_str(p->temp, arg0), p->temp);
            md_array_push(p->define_values, md_alloc_str(p->temp, md_str_trim(value)), p->temp);
        }
    } else if (md_str_eq_cstr(word, "undef")) {
        for (size_t i = 0; i < md_array_size(p->defines); ++i) {
            if (md_str_eq(p->defines[i], arg0)) {
                p->defines[i] = *md_array_last(p->defines);
                md_array_pop(p->defines);
                p->define_values[i] = *md_array_last(p->define_values);
                md_array_pop(p->define_values);
                break;
            }
        }
    } else if (md_str_eq_cstr(word, "include")) {
        parse_include(p, args, folder);
    } else {
        MD_LOG_INFO("itp: ignoring unsupported directive '" MD_STR_FMT "'", MD_STR_ARG(line));
    }
}

static bool parse_text(itp_parser_t* p, md_str_t text, md_str_t folder) {
    md_str_writer_t joined = md_str_writer_create(p->temp);
    bool continuing = false;

    md_str_t raw;
    while (md_parse_next_line(&raw, &text)) {
        md_str_t line = md_str_trim_end(raw);

        // Line continuation, before comments like the C preprocessor it imitates
        if (line.len > 0 && line.ptr[line.len - 1] == '\\') {
            md_str_writer_push_str(&joined, md_str_substr(line, 0, line.len - 1));
            md_str_writer_push_char(&joined, ' ');
            continuing = true;
            continue;
        }
        if (continuing) {
            md_str_writer_push_str(&joined, line);
            line = md_str_writer_to_str(&joined);
            continuing = false;
        }

        line = md_str_substr(line, 0, md_str_find_char(line, ';'));
        line = md_str_trim(line);

        if (line.len > 0) {
            if (line.ptr[0] == '#') {
                parse_directive(p, line, folder);
            } else if (parser_active(p)) {
                if (line.ptr[0] == '[') {
                    size_t close = 0;
                    if ((close = md_str_find_char(line, ']')) != MD_STR_NPOS) {
                        md_str_t name = md_str_trim(md_str_substr(line, 1, close - 1));
                        p->section = section_from_name(name);
                        if (md_str_eq_cstr_ignore_case(name, "intermolecular_interactions")) {
                            // Global atom indices from here on, nothing that belongs to a moleculetype
                            p->mol = -1;
                        }
                        if (p->section == SECTION_MOLECULES || p->section == SECTION_SYSTEM) {
                            p->mol = -1;
                        }
                    } else {
                        MD_LOG_INFO("itp: malformed section header '" MD_STR_FMT "'", MD_STR_ARG(line));
                        p->section = SECTION_IGNORE;
                    }
                } else {
                    parse_data_line(p, line);
                }
            }
        }

        if (!continuing) {
            md_str_writer_reset(&joined);
        }
        if (p->error) return false;
    }
    return true;
}

static int compare_pair(const void* a, const void* b) {
    const md_atom_pair_t* pa = (const md_atom_pair_t*)a;
    const md_atom_pair_t* pb = (const md_atom_pair_t*)b;
    if (pa->idx[0] != pb->idx[0]) return pa->idx[0] < pb->idx[0] ? -1 : 1;
    if (pa->idx[1] != pb->idx[1]) return pa->idx[1] < pb->idx[1] ? -1 : 1;
    return 0;
}

static size_t sort_unique_pairs(md_atom_pair_t* pairs, size_t count) {
    if (count < 2) return count;
    qsort(pairs, count, sizeof(md_atom_pair_t), compare_pair);
    size_t w = 1;
    for (size_t r = 1; r < count; ++r) {
        if (compare_pair(&pairs[r], &pairs[w - 1]) != 0) pairs[w++] = pairs[r];
    }
    return w;
}

bool md_itp_data_parse_str(md_itp_data_t* data, md_str_t str, md_str_t base_folder, md_allocator_i* alloc) {
    MD_ASSERT(data);
    MD_ASSERT(alloc);

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    itp_parser_t p = {
        .data  = data,
        .alloc = alloc,
        .temp  = md_temp_allocator(temp),
        .mol   = -1,
    };

    bool ok = parse_text(&p, str, base_folder);
    if (ok && p.cond_depth != 0) {
        MD_LOG_ERROR("itp: missing #endif");
        ok = false;
    }

    // Bonds, constraints and settles may name the same pair more than once, and an elastic bond may double a bond
    for (size_t i = 0; i < md_array_size(data->moleculetypes); ++i) {
        md_itp_moleculetype_t* mol = &data->moleculetypes[i];
        md_array_shrink(mol->bonds, sort_unique_pairs(mol->bonds, md_array_size(mol->bonds)));
        size_t n = sort_unique_pairs(mol->elastic_bonds, md_array_size(mol->elastic_bonds));
        const size_t num_bonds = md_array_size(mol->bonds);
        size_t w = 0;
        for (size_t r = 0, j = 0; r < n; ++r) {
            while (j < num_bonds && compare_pair(&mol->bonds[j], &mol->elastic_bonds[r]) < 0) ++j;
            if (j < num_bonds && compare_pair(&mol->bonds[j], &mol->elastic_bonds[r]) == 0) continue;
            mol->elastic_bonds[w++] = mol->elastic_bonds[r];
        }
        md_array_shrink(mol->elastic_bonds, w);
    }

    md_temp_end(temp);
    return ok;
}

static bool md_itp_data_parse_file(md_itp_data_t* data, md_str_t filename, md_allocator_i* alloc) {
    MD_ASSERT(data);
    MD_ASSERT(alloc);

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    bool ok = false;
    md_str_t text = md_load_textfile(filename, md_temp_allocator(temp));
    if (md_str_empty(text)) {
        MD_LOG_ERROR("Could not open topology file '" MD_STR_FMT "'", MD_STR_ARG(filename));
    } else {
        md_str_t folder = md_path_folder(filename);
        ok = md_itp_data_parse_str(data, text, folder, alloc);
    }
    md_temp_end(temp);
    return ok;
}

void md_itp_data_free(md_itp_data_t* data, md_allocator_i* alloc) {
    MD_ASSERT(data);
    MD_ASSERT(alloc);
    for (size_t i = 0; i < md_array_size(data->atomtypes); ++i) {
        md_free_str(alloc, data->atomtypes[i].name);
    }
    for (size_t i = 0; i < md_array_size(data->moleculetypes); ++i) {
        md_itp_moleculetype_t* mol = &data->moleculetypes[i];
        for (size_t j = 0; j < md_array_size(mol->atoms); ++j) {
            md_free_str(alloc, mol->atoms[j].type);
            md_free_str(alloc, mol->atoms[j].name);
            md_free_str(alloc, mol->atoms[j].res_name);
        }
        md_free_str(alloc, mol->name);
        md_array_free(mol->atoms, alloc);
        md_array_free(mol->bonds, alloc);
        md_array_free(mol->elastic_bonds, alloc);
    }
    for (size_t i = 0; i < md_array_size(data->molecules); ++i) {
        md_free_str(alloc, data->molecules[i].name);
    }
    if (!md_str_empty(data->system_name)) md_free_str(alloc, data->system_name);
    md_array_free(data->atomtypes, alloc);
    md_array_free(data->moleculetypes, alloc);
    md_array_free(data->molecules, alloc);
    md_memset(data, 0, sizeof(*data));
}

// ### MATCHING ###

static inline bool names_match(md_str_t sys_name, md_str_t top_name) {
    if (md_str_eq(sys_name, top_name)) return true;
    // Structure formats truncate: gro keeps 5 characters, pdb 4 (3 for residues), the system label 6
    return sys_name.len >= 3 && top_name.len > sys_name.len && md_str_begins_with(top_name, sys_name);
}

typedef struct {
    const md_system_t* sys;
    int32_t* atom_res;      // [atom] -> residue, NULL when the system has no residues
} match_ctx_t;

// Atom names alone are ambiguous for repeating polymers: two consecutive 50-mers carry exactly the names
// of one 100-mer. So a molecule must also agree with the system's residues: it starts and ends on a
// residue boundary, and its own residue changes (resnr or residue name) fall exactly where the system's do.
static bool moleculetype_matches_at(const match_ctx_t* ctx, const md_itp_moleculetype_t* mol, size_t offset) {
    const md_system_t* sys = ctx->sys;
    const size_t n = md_array_size(mol->atoms);
    if (n == 0 || offset + n > sys->atom.count) return false;

    for (size_t i = 0; i < n; ++i) {
        if (!names_match(md_atom_name(&sys->atom, offset + i), mol->atoms[i].name)) return false;
    }

    if (ctx->atom_res) {
        const int32_t* ac = ctx->atom_res;
        if (offset > 0 && ac[offset - 1] == ac[offset]) return false;
        if (offset + n < sys->atom.count && ac[offset + n - 1] == ac[offset + n]) return false;
        for (size_t i = 0; i < n; ++i) {
            const bool top_new = i > 0 && (mol->atoms[i].res_nr != mol->atoms[i - 1].res_nr || !md_str_eq(mol->atoms[i].res_name, mol->atoms[i - 1].res_name));
            const bool sys_new = i > 0 && ac[offset + i] != ac[offset + i - 1];
            if (top_new != sys_new) return false;
            if ((i == 0 || sys_new) && mol->atoms[i].res_name.len) {     // No residue name (md_itp_data_define_from_system): any
                if (!names_match(md_system_residue_name(sys, (size_t)ac[offset + i]), mol->atoms[i].res_name)) return false;
            }
        }
    }
    return true;
}

static int64_t find_moleculetype(const md_itp_data_t* data, md_str_t name) {
    for (size_t i = 0; i < md_array_size(data->moleculetypes); ++i) {
        if (md_str_eq(data->moleculetypes[i].name, name)) return (int64_t)i;
    }
    for (size_t i = 0; i < md_array_size(data->moleculetypes); ++i) {
        if (md_str_eq_ignore_case(data->moleculetypes[i].name, name)) return (int64_t)i;
    }
    return -1;
}

static bool match_sequential(md_itp_instance_t** out, const match_ctx_t* ctx, const md_itp_data_t* data, md_allocator_i* alloc) {
    size_t offset = 0;
    for (size_t e = 0; e < md_array_size(data->molecules); ++e) {
        const md_itp_molecules_t* entry = &data->molecules[e];
        const int64_t type = find_moleculetype(data, entry->name);
        if (type < 0) {
            MD_LOG_INFO("itp: [ molecules ] names '" MD_STR_FMT "', which has no [ moleculetype ]", MD_STR_ARG(entry->name));
            return false;
        }
        const md_itp_moleculetype_t* mol = &data->moleculetypes[type];
        for (int32_t c = 0; c < entry->count; ++c) {
            if (!moleculetype_matches_at(ctx, mol, offset)) {
                MD_LOG_INFO("itp: molecule %d of '" MD_STR_FMT "' does not match the system at atom %zu", c + 1, MD_STR_ARG(entry->name), offset + 1);
                return false;
            }
            md_itp_instance_t inst = { (uint32_t)type, (uint32_t)offset };
            md_array_push(*out, inst, alloc);
            offset += md_array_size(mol->atoms);
        }
    }
    if (offset != ctx->sys->atom.count) {
        MD_LOG_INFO("itp: [ molecules ] covers %zu atoms, the system has %zu", offset, ctx->sys->atom.count);
    }
    return true;
}

static void match_scan(md_itp_instance_t** out, const match_ctx_t* ctx, const md_itp_data_t* data, md_allocator_i* alloc) {
    const md_system_t* sys = ctx->sys;
    const size_t num_types = md_array_size(data->moleculetypes);
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);

    // Longest first, so that a molecule is not claimed by a smaller moleculetype that happens to fit its start
    size_t* order = md_temp_alloc_array(temp, size_t, num_types);
    for (size_t i = 0; i < num_types; ++i) order[i] = i;
    for (size_t i = 1; i < num_types; ++i) {
        size_t k = order[i];
        size_t j = i;
        while (j > 0 && md_array_size(data->moleculetypes[order[j - 1]].atoms) < md_array_size(data->moleculetypes[k].atoms)) {
            order[j] = order[j - 1];
            --j;
        }
        order[j] = k;
    }

    size_t offset = 0;
    while (offset < sys->atom.count) {
        size_t step = 1;
        for (size_t o = 0; o < num_types; ++o) {
            const md_itp_moleculetype_t* mol = &data->moleculetypes[order[o]];
            if (moleculetype_matches_at(ctx, mol, offset)) {
                md_itp_instance_t inst = { (uint32_t)order[o], (uint32_t)offset };
                md_array_push(*out, inst, alloc);
                step = md_array_size(mol->atoms);
                break;
            }
        }
        if (step == 1 && ctx->atom_res) {
            // Nothing starts here: a molecule can only start on a residue boundary, so skip the rest of this residue
            const int32_t c = ctx->atom_res[offset];
            while (offset + step < sys->atom.count && ctx->atom_res[offset + step] == c) ++step;
        }
        offset += step;
    }

    md_temp_end(temp);
}

size_t md_itp_match_system(md_itp_instance_t** out_instances, const md_itp_data_t* data, const md_system_t* sys, md_allocator_i* alloc) {
    MD_ASSERT(out_instances);
    MD_ASSERT(data);
    MD_ASSERT(sys);
    MD_ASSERT(alloc);

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    match_ctx_t ctx = { .sys = sys };
    if (sys->residue.count > 0 && sys->residue.atom_offset) {
        ctx.atom_res = md_temp_alloc_array(temp, int32_t, sys->atom.count);
        for (size_t i = 0; i < sys->atom.count; ++i) ctx.atom_res[i] = -1;
        for (size_t c = 0; c < sys->residue.count; ++c) {
            md_urange_t range = md_system_residue_atom_range(sys, c);
            for (uint32_t i = range.beg; i < range.end && i < sys->atom.count; ++i) ctx.atom_res[i] = (int32_t)c;
        }
    }

    const size_t beg = md_array_size(*out_instances);
    bool done = false;
    if (md_array_size(data->molecules) > 0) {
        done = match_sequential(out_instances, &ctx, data, alloc);
        if (!done) {
            MD_LOG_INFO("itp: [ molecules ] does not describe the system in order, placing molecules by atom and residue names instead");
            md_array_shrink(*out_instances, beg);
        }
    }
    if (!done) {
        match_scan(out_instances, &ctx, data, alloc);
    }

    md_temp_end(temp);
    return md_array_size(*out_instances) - beg;
}

// ### MOLECULE TYPES FROM THE SYSTEM ###

// The atoms [a, a + n) and [b, b + n) are the same sequence: their particle types (a type is its name, as matched here)
static inline bool atoms_same(const md_system_t* sys, size_t a, size_t b, size_t n) {
    return md_memcmp(sys->atom.type_idx + a, sys->atom.type_idx + b, n * sizeof(*sys->atom.type_idx)) == 0;
}

// The k residues from r and the k from s: the same numbers of atoms and the same names
static bool residues_same(const md_system_t* sys, size_t r, size_t s, size_t k) {
    const uint32_t* ao = sys->residue.atom_offset;
    for (size_t i = 0; i < k; ++i) {
        if (ao[r + i + 1] - ao[r + i] != ao[s + i + 1] - ao[s + i]) return false;
        if (!md_str_eq(md_system_residue_name(sys, r + i), md_system_residue_name(sys, s + i))) return false;
    }
    return true;
}

// The unit of count copies from atom off, residue r (which starts there), as whole residues: the fewest k residues the
// next count copies repeat and the atoms after them do not continue (unless the next entry is of the same name, which
// does: a membrane's two leaflets). 0 for none.
static size_t unit_of_residues(const md_system_t* sys, size_t off, size_t r, size_t count, bool may_continue) {
    const size_t num_res = sys->residue.count;
    const uint32_t* ao = sys->residue.atom_offset;
    for (size_t k = 1; r + k * count <= num_res; ++k) {
        const size_t p = ao[r + k] - off;
        bool same = true;
        for (size_t j = 1; j < count && same; ++j) {
            same = residues_same(sys, r, r + j * k, k) && atoms_same(sys, off, off + j * p, p);
        }
        if (!same) continue;
        const size_t next = r + count * k;
        if (!may_continue && next + k <= num_res && residues_same(sys, r, next, k) && atoms_same(sys, off, ao[next], p)) continue;    // Continued
        return p;
    }
    return 0;
}

// The unit of an entry of count copies from atom off (residue r starts there), and whether its copies split residue r.
// One copy has its extent from what follows: the fewest residues after which the next entry (next, of next_count
// copies; -1 for none) fits, judged without looking further.
static size_t entry_unit(const md_system_t* sys, const md_itp_data_t* data, size_t off, size_t r, size_t count, int64_t next,
                         size_t next_count, bool may_continue, bool* split) {
    const size_t num_res = sys->residue.count;
    const uint32_t* ao = sys->residue.atom_offset;
    const size_t res_atoms = ao[r + 1] - off;
    *split = false;
    if (count == 1) {
        if (next < 0) return sys->atom.count - off;     // The last: the rest of the system
        if (next_count == 0) return res_atoms;          // Not looking further
        const md_str_t next_name = data->molecules[next].name;
        const int64_t next_type = find_moleculetype(data, next_name);
        const match_ctx_t ctx = { .sys = sys };
        for (size_t k = 1; r + k < num_res; ++k) {
            const size_t p = ao[r + k] - off;
            bool fits;
            if (next_type >= 0) {
                fits = moleculetype_matches_at(&ctx, &data->moleculetypes[next_type], off + p);
            } else {
                bool next_split;
                fits = entry_unit(sys, data, off + p, r + k, next_count, -1, 0, false, &next_split) > 0;
            }
            if (fits) return p;
        }
        return 0;
    }
    size_t p = unit_of_residues(sys, off, r, count, may_continue);
    if (!p && res_atoms % count == 0) {
        // The copies in one residue
        const size_t q = res_atoms / count;
        bool same = true;
        for (size_t j = 1; j < count && same; ++j) same = atoms_same(sys, off, off + j * q, q);
        if (same) {
            p = q;
            *split = true;
        }
    }
    return p;
}

// A type of copies split from one residue takes no residue name: bentopy's is the placement's tag (mmFAD, miFAD: one FAD
// placed in two compartments), not the molecule's
static void push_from_system(md_itp_data_t* data, md_str_t name, const md_system_t* sys, size_t off, size_t n, bool split, md_allocator_i* alloc) {
    md_itp_moleculetype_t mol = { .name = md_alloc_str(alloc, name), .nrexcl = 0, .from_system = true };
    md_array_resize(mol.atoms, n, alloc);
    md_residue_idx_t res = md_system_residue_find_by_atom_idx(sys, off);
    int32_t res_nr = 1;
    for (size_t i = 0; i < n; ++i) {
        const size_t a = off + i;
        if (res >= 0 && i > 0 && a >= md_system_residue_atom_range(sys, (size_t)res).end) {
            res += 1;
            res_nr += 1;
        }
        md_str_t atom_name = md_atom_name(&sys->atom, a);
        md_str_t res_name  = (res >= 0 && !split) ? md_system_residue_name(sys, (size_t)res) : MD_STR_LIT("");
        mol.atoms[i] = (md_itp_atom_t){
            .type = md_alloc_str(alloc, atom_name),
            .name = md_alloc_str(alloc, atom_name),
            .res_name = md_alloc_str(alloc, res_name),
            .res_nr = res_nr,
        };
    }
    md_array_push(data->moleculetypes, mol, alloc);
}

typedef struct {
    uint32_t res;       // The residue split
    uint32_t count;     // into this many, of
    uint32_t size;      // this many atoms each
} res_split_t;

// The residues split, one residue per copy: a copy of the residue's name and number each
static void split_residues(md_system_t* sys, const res_split_t* splits, size_t num_splits) {
    md_residue_data_t* res = &sys->residue;
    size_t added = 0;
    for (size_t i = 0; i < num_splits; ++i) added += splits[i].count - 1;
    if (!added) return;
    const size_t old_count = res->count;
    const size_t new_count = old_count + added;
    md_label_t* name = 0;
    md_sequence_id_t* seq_id = 0;
    uint32_t* atom_offset = 0;
    uint8_t* typed_kind = 0;
    md_array_resize(name, new_count, sys->alloc);
    md_array_resize(seq_id, new_count, sys->alloc);
    md_array_resize(atom_offset, new_count + 1, sys->alloc);
    if (res->typed_kind) md_array_resize(typed_kind, new_count, sys->alloc);
    size_t out = 0;
    size_t s = 0;
    for (size_t r = 0; r < old_count; ++r) {
        const bool split = s < num_splits && splits[s].res == r;
        const size_t copies = split ? splits[s].count : 1;
        const size_t size   = split ? splits[s].size : 0;
        for (size_t c = 0; c < copies; ++c) {
            name[out] = res->name[r];
            seq_id[out] = res->seq_id[r];
            atom_offset[out] = res->atom_offset[r] + (uint32_t)(c * size);
            if (typed_kind) typed_kind[out] = res->typed_kind[r];
            out += 1;
        }
        s += split ? 1 : 0;
    }
    atom_offset[out] = res->atom_offset[old_count];
    MD_ASSERT(out == new_count);
    md_array_free(res->name, sys->alloc);
    md_array_free(res->seq_id, sys->alloc);
    md_array_free(res->atom_offset, sys->alloc);
    if (res->typed_kind) md_array_free(res->typed_kind, sys->alloc);
    res->name = name;
    res->seq_id = seq_id;
    res->atom_offset = atom_offset;
    res->typed_kind = typed_kind;
    res->count = new_count;
}

size_t md_itp_data_define_from_system(md_itp_data_t* data, md_system_t* sys, md_allocator_i* alloc) {
    MD_ASSERT(data);
    MD_ASSERT(sys);
    MD_ASSERT(alloc);
    const size_t num_entries = md_array_size(data->molecules);
    if (!num_entries || !sys->atom.count || !sys->atom.type_idx || !sys->residue.count || !sys->residue.atom_offset) return 0;

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);
    res_split_t* splits = 0;
    size_t defined = 0;
    size_t off = 0;
    const size_t atom_count = sys->atom.count;

    for (size_t e = 0; e < num_entries && off < atom_count; ) {
        // One entry at a time: the next of the same name finds the type this one defines (bentopy writes the two leaflets
        // of a membrane as two, and a molecule placed twice as two placements, a residue each)
        const md_str_t name = data->molecules[e].name;
        const size_t count = data->molecules[e].count > 0 ? (size_t)data->molecules[e].count : 0;
        e += 1;
        if (!count) continue;

        const int64_t type = find_moleculetype(data, name);
        if (type >= 0) {
            const size_t n = md_array_size(data->moleculetypes[type].atoms);
            if (data->moleculetypes[type].from_system && n && count > 1) {
                // Placed again (a second placement): its copies in one residue of their own, split as the first's
                const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, off);
                if (r >= 0 && md_system_residue_atom_range(sys, (size_t)r).beg == off &&
                    md_system_residue_atom_range(sys, (size_t)r).end - off == n * count) {
                    md_array_push(splits, ((res_split_t){ (uint32_t)r, (uint32_t)count, (uint32_t)n }), temp_arena);
                }
            }
            off += n * count;
            continue;
        }

        const md_residue_idx_t r = md_system_residue_find_by_atom_idx(sys, off);
        if (r < 0 || md_system_residue_atom_range(sys, (size_t)r).beg != off) {
            MD_LOG_INFO("itp: '" MD_STR_FMT "' would start at atom %zu, inside a residue: not defined from the system", MD_STR_ARG(name), off + 1);
            break;
        }
        // The next entry, for the extent of one copy, and whether it may continue this one
        const int64_t next = e < num_entries ? (int64_t)e : -1;
        const size_t next_count = next >= 0 && data->molecules[next].count > 0 ? (size_t)data->molecules[next].count : 0;
        const bool may_continue = next >= 0 && md_str_eq(data->molecules[next].name, name);
        bool split = false;
        const size_t p = entry_unit(sys, data, off, (size_t)r, count, next, next_count, may_continue, &split);
        if (split) md_array_push(splits, ((res_split_t){ (uint32_t)r, (uint32_t)count, (uint32_t)p }), temp_arena);
        if (!p || off + p * count > atom_count) {
            MD_LOG_INFO("itp: no copies of '" MD_STR_FMT "' found from atom %zu: not defined from the system", MD_STR_ARG(name), off + 1);
            break;
        }
        // The residues as they will be (a copy of the split residue), which the type takes its residue names from
        push_from_system(data, name, sys, off, p, split, alloc);
        defined += 1;
        off += p * count;
    }

    split_residues(sys, splits, md_array_size(splits));
    if (defined) MD_LOG_INFO("itp: %zu molecule types defined by their first copies in the system (no [ moleculetype ] for them)", defined);
    md_temp_end(temp);
    return defined;
}

// ### APPLICATION ###

static const md_itp_atomtype_t* find_atomtype(const md_itp_data_t* data, md_str_t name) {
    for (size_t i = 0; i < md_array_size(data->atomtypes); ++i) {
        if (md_str_eq(data->atomtypes[i].name, name)) return &data->atomtypes[i];
    }
    return NULL;
}

bool md_itp_system_supplement(md_system_t* sys, const md_itp_data_t* data) {
    MD_ASSERT(sys);
    MD_ASSERT(data);

    if (!sys->alloc || sys->atom.count == 0) {
        MD_LOG_ERROR("A topology can only supplement a loaded system");
        return false;
    }

    const size_t atom_count = sys->atom.count;
    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);
    bool result = false;

    // Molecule types [ molecules ] names but the topology does not define: by their first copies, in a copy of the data
    md_itp_data_t local = *data;
    for (size_t e = 0; e < md_array_size(data->molecules); ++e) {
        if (find_moleculetype(data, data->molecules[e].name) < 0) {
            local.moleculetypes = 0;
            md_array_push_array(local.moleculetypes, data->moleculetypes, md_array_size(data->moleculetypes), temp_arena);
            md_itp_data_define_from_system(&local, sys, temp_arena);
            data = &local;
            break;
        }
    }

    md_itp_instance_t* instances = 0;
    const size_t num_instances = md_itp_match_system(&instances, data, sys, temp_arena);
    if (num_instances == 0) {
        MD_LOG_ERROR("None of the topology's molecules match the loaded system");
        goto done;
    }

    // Charge and mass per moleculetype atom, resolved against the atomtypes once rather than per instance
    const size_t num_types = md_array_size(data->moleculetypes);
    float** type_charge = md_temp_alloc_array(temp, float*, num_types);
    float** type_mass   = md_temp_alloc_array(temp, float*, num_types);
    for (size_t t = 0; t < num_types; ++t) {
        const md_itp_moleculetype_t* mol = &data->moleculetypes[t];
        const size_t n = md_array_size(mol->atoms);
        type_charge[t] = md_temp_alloc_array(temp, float, n);
        type_mass[t]   = md_temp_alloc_array(temp, float, n);
        for (size_t i = 0; i < n; ++i) {
            const md_itp_atom_t* atom = &mol->atoms[i];
            const md_itp_atomtype_t* at = (!atom->has_charge || !atom->has_mass) ? find_atomtype(data, atom->type) : NULL;
            type_charge[t][i] = atom->has_charge ? atom->charge : (at ? at->charge : NAN);
            type_mass[t][i]   = atom->has_mass   ? atom->mass   : (at ? at->mass   : NAN);
        }
    }

    uint8_t* covered = md_temp_alloc_array(temp, uint8_t, atom_count);
    float*   charge  = md_temp_alloc_array(temp, float, atom_count);
    float*   mass    = md_temp_alloc_array(temp, float, atom_count);
    md_memset(covered, 0, atom_count);
    for (size_t i = 0; i < atom_count; ++i) {
        charge[i] = NAN;
        mass[i]   = NAN;
    }

    size_t num_topology_bonds = 0;
    size_t num_covered = 0;
    for (size_t k = 0; k < num_instances; ++k) {
        const uint32_t t = instances[k].type;
        const md_itp_moleculetype_t* mol = &data->moleculetypes[t];
        const size_t off = instances[k].atom_offset;
        const size_t n = md_array_size(mol->atoms);
        if (mol->from_system) continue;     // Gives nothing but the molecule: its bonds are inferred
        for (size_t i = 0; i < n; ++i) {
            covered[off + i] = 1;
            charge[off + i]  = type_charge[t][i];
            mass[off + i]    = type_mass[t][i];
        }
        num_covered += n;
        num_topology_bonds += md_array_size(mol->bonds) + md_array_size(mol->elastic_bonds);
    }

    // ## Bonds given: those the topology gives, of the atoms of the molecules it covers, which have these and no others
    // (bonds_complete). Laid out as [kept] [kept topology] [new topology] [interactions]: what is given between two
    // covered atoms is replaced, but for the interactions; the user's edits are apart (md_system_t::bond_edit).
    {
        // As arrays: compact after an inference (md_bond_list_t, COMPACT)
        md_temp_scope_t given_temp = md_temp_begin_avoid(sys->alloc);
        md_bond_list_t old_list;
        md_bond_list_expand(&old_list, &sys->given_bond, md_temp_allocator(given_temp));
        const md_bond_list_t* old = &old_list;
        const size_t old_count = md_bond_list_count(old);
        md_bond_list_t given = {0};
        md_array_ensure(given.pairs, old_count + num_topology_bonds, sys->alloc);
        md_array_ensure(given.flags, old_count + num_topology_bonds, sys->alloc);

        for (int pass = 0; pass < 2; ++pass) {
            for (size_t i = 0; i < old_count; ++i) {
                const md_atom_pair_t  pair = old->pairs[i];
                if (md_bond_is_interaction(old->flags[i])) continue;
                if ((md_bond_origin(old->flags[i]) == MD_BOND_ORIGIN_TOPOLOGY) != (pass == 1)) continue;
                const bool valid = pair.idx[0] >= 0 && pair.idx[1] >= 0 && (size_t)pair.idx[0] < atom_count && (size_t)pair.idx[1] < atom_count;
                if (valid && covered[pair.idx[0]] && covered[pair.idx[1]]) continue;  // Replaced by the topology
                md_array_push_no_grow(given.pairs, pair);
                md_array_push_no_grow(given.flags, old->flags[i]);
            }
        }

        for (size_t k = 0; k < num_instances; ++k) {
            const md_itp_moleculetype_t* mol = &data->moleculetypes[instances[k].type];
            const md_atom_idx_t off = (md_atom_idx_t)instances[k].atom_offset;
            for (size_t b = 0; b < md_array_size(mol->bonds); ++b) {
                const md_atom_pair_t pair = {{ off + mol->bonds[b].idx[0], off + mol->bonds[b].idx[1] }};
                md_array_push_no_grow(given.pairs, pair);
                md_array_push_no_grow(given.flags, md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_TOPOLOGY));
            }
            for (size_t b = 0; b < md_array_size(mol->elastic_bonds); ++b) {
                const md_atom_pair_t pair = {{ off + mol->elastic_bonds[b].idx[0], off + mol->elastic_bonds[b].idx[1] }};
                md_array_push_no_grow(given.pairs, pair);
                md_array_push_no_grow(given.flags, md_bond_flags_set_origin((md_bond_flags_t)MD_BOND_KIND_ELASTIC, MD_BOND_ORIGIN_TOPOLOGY));
            }
        }

        // The interactions are not the topology's: kept as they are
        for (size_t i = 0; i < old_count; ++i) {
            if (!md_bond_is_interaction(old->flags[i])) continue;
            md_array_push_no_grow(given.pairs, old->pairs[i]);
            md_array_push_no_grow(given.flags, old->flags[i]);
        }

        md_temp_end(given_temp);
        md_bond_list_free(&sys->given_bond, sys->alloc);
        sys->given_bond = given;

        if (md_array_size(sys->atom.bonds_complete) != atom_count) {
            md_array_resize(sys->atom.bonds_complete, atom_count, sys->alloc);
            md_memset(sys->atom.bonds_complete, 0, atom_count);
        }
        for (size_t i = 0; i < atom_count; ++i) sys->atom.bonds_complete[i] |= covered[i];
        md_system_topology_changed(sys);
    }

    // ## Charge and mass, replacing what an earlier topology (or the structure file) published: a column that is
    // there already is not created again
    if (sys->attributes.alloc) {
        md_attributes_remove_prefix(&sys->attributes, MD_STR_LIT("atom/charge"));
        md_attributes_remove_prefix(&sys->attributes, MD_STR_LIT("atom/mass"));
        md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/charge"), md_unit_elementary_charge(), 1, charge, atom_count);
        md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/mass"),   md_unit_dalton(),            1, mass,   atom_count);
    }

    // ## Beads
    // A structure file does not say what its particles are, and a coarse grained molecule the force field database
    // does not know (a lipopolysaccharide, a ganglioside of a topology of its own) has its beads taken for elements by
    // their names: the C1A of a tail for a carbon, the PO1 of a phosphate for a phosphorus, the AM1 of an amide for
    // americium. The masses of the topology tell: a bead stands for several atoms. An atom is like a bead when its mass
    // is at least BEAD_MIN_MASS and off that of its element by a factor of two or more, or it has none: a united atom
    // CH3 is 15 Da, a hydrogen of hydrogen mass repartitioning 3, a carbon which gave it some 10, a Martini bead 36 to 72.
    // The particle types of a molecule whose atoms are almost all like beads are beads, unless an atom of another molecule
    // shares the type.
    if (sys->atom.type_idx && sys->atom.type.count > 0 && sys->atom.type.z) {
        const float BEAD_MIN_MASS = 20.0f;
        const size_t num_particle_types = sys->atom.type.count;
        uint8_t* bead = md_temp_alloc_array(temp, uint8_t, num_particle_types); // 0 unseen, 1 of beads, 2 of atoms
        md_memset(bead, 0, num_particle_types);
        for (size_t k = 0; k < num_instances; ++k) {
            const md_itp_moleculetype_t* mol = &data->moleculetypes[instances[k].type];
            if (mol->from_system) continue;     // No masses to tell
            const size_t off = instances[k].atom_offset;
            const size_t n = md_array_size(mol->atoms);
            size_t like = 0;
            for (size_t i = 0; i < n; ++i) {
                const size_t t = sys->atom.type_idx[off + i];
                if (t >= num_particle_types) continue;
                const float m = mass[off + i];
                const md_atomic_number_t z = sys->atom.type.z[t];
                const float element_mass = z ? md_atomic_number_mass(z) : 0.0f;
                like += (m >= BEAD_MIN_MASS && (z == 0 || m >= 2.0f * element_mass || 2.0f * m <= element_mass)) ? 1 : 0;
            }
            const uint8_t mark = (n > 0 && 10 * like >= 9 * n) ? 1 : 2;
            for (size_t i = 0; i < n; ++i) {
                const size_t t = sys->atom.type_idx[off + i];
                if (t < num_particle_types && bead[t] != 2) bead[t] = mark;
            }
        }
        for (size_t i = 0; i < atom_count; ++i) {
            const size_t t = sys->atom.type_idx[i];
            if (!covered[i] && t < num_particle_types) bead[t] = 2;
        }
        if (md_array_size(sys->atom.type.flags) < num_particle_types) {
            const size_t size = md_array_size(sys->atom.type.flags);
            md_array_resize(sys->atom.type.flags, num_particle_types, sys->alloc);
            md_memset(sys->atom.type.flags + size, 0, (num_particle_types - size) * sizeof(md_particle_type_flags_t));
        }
        size_t num_bead_types = 0;
        for (size_t t = 1; t < num_particle_types; ++t) {
            if (bead[t] != 1 || md_particle_type_flags_particle_kind(sys->atom.type.flags[t]) != MD_PARTICLE_ATOM) continue;
            sys->atom.type.flags[t] = md_particle_type_flags_set_particle_kind(sys->atom.type.flags[t], MD_PARTICLE_BEAD);
            sys->atom.type.z[t] = 0;
            // The mass of its element was a guess: the topology's, below, where the beads of the type agree on one
            if (sys->atom.type.mass) sys->atom.type.mass[t] = 0.0f;
            num_bead_types += 1;
        }
        if (num_bead_types) {
            MD_LOG_INFO("Topology: %zu atom types are coarse grained beads by their masses", num_bead_types);
        }
    }

    // ## Blank type masses
    // Only where the type has none, and only when every matched atom of the type agrees: a type is shared
    // by atoms the topology may give different masses (the end beads of a chain), and picking one of them
    // would be a guess dressed up as data. 'atom/mass' carries the per atom truth either way.
    if (sys->atom.type_idx && sys->atom.type.count > 0 && sys->atom.type.mass) {
        const size_t num_particle_types = sys->atom.type.count;
        float*   fill  = md_temp_alloc_array(temp, float,   num_particle_types);
        uint8_t* state = md_temp_alloc_array(temp, uint8_t, num_particle_types); // 0 unseen, 1 agreeing, 2 conflicting
        md_memset(state, 0, num_particle_types);
        for (size_t i = 0; i < atom_count; ++i) {
            if (!covered[i]) continue;
            const size_t t = sys->atom.type_idx[i];
            if (t >= num_particle_types || sys->atom.type.mass[t] != 0.0f) continue;
            const float m = mass[i];
            if (!(m > 0.0f)) {
                state[t] = 2;
            } else if (state[t] == 0) {
                fill[t] = m;
                state[t] = 1;
            } else if (state[t] == 1 && fill[t] != m) {
                state[t] = 2;
            }
        }
        for (size_t t = 0; t < num_particle_types; ++t) {
            if (state[t] == 1) sys->atom.type.mass[t] = fill[t];
        }
    }

    // ## Molecules
    // The matched molecules are the units of the system, each of its molecule type (md_instance_data_t), where the
    // structure gave none: a GRO file has no units of its own, and the molecule types of its topology are what GROMACS
    // makes molecules of. A structure which gave units (the chains of a PDB file) keeps them. The residues between
    // the matched molecules are units of their own, of no type.
    if (sys->instance.count == 0 && sys->residue.count > 0) {
        // Without units there are no given molecule types: those of the topology are
        md_molecule_type_data_free(&sys->instance.mol_type, sys->alloc);
        md_molecule_type_idx_t* mol_type = md_temp_alloc_array(temp, md_molecule_type_idx_t, num_types + 1);
        for (size_t t = 0; t < num_types; ++t) mol_type[t] = -1;
        const size_t num_res = sys->residue.count;
        uint32_t covered_res = 0;
        bool ok = true;
        for (size_t k = 0; k < num_instances && ok; ++k) {
            const uint32_t t = instances[k].type;
            const size_t off = instances[k].atom_offset;
            const size_t n = md_array_size(data->moleculetypes[t].atoms);
            const md_residue_idx_t res_beg = md_system_residue_find_by_atom_idx(sys, off);
            const md_residue_idx_t res_last = n ? md_system_residue_find_by_atom_idx(sys, off + n - 1) : -1;
            if (res_beg < 0 || res_last < res_beg || (uint32_t)res_beg < covered_res ||
                md_system_residue_atom_range(sys, (size_t)res_beg).beg != off ||
                md_system_residue_atom_range(sys, (size_t)res_last).end != off + n) {
                ok = false;     // Not on residue boundaries: the molecules cannot be told by their residues
                break;
            }
            if (covered_res < (uint32_t)res_beg) {
                md_array_push(sys->instance.id, (md_label_t){0}, sys->alloc);
                md_array_push(sys->instance.auth_id, (md_label_t){0}, sys->alloc);
                md_array_push(sys->instance.res_offset, covered_res, sys->alloc);
                md_array_push(sys->instance.part_type_idx, -1, sys->alloc);
                md_array_push(sys->instance.mol_type_idx, -1, sys->alloc);
                sys->instance.count += 1;
            }
            if (mol_type[t] < 0) {
                mol_type[t] = md_molecule_type_data_push(&sys->instance.mol_type, data->moleculetypes[t].name, MD_MOLECULE_TYPE_FLAG_NONE, sys->alloc);
            }
            md_array_push(sys->instance.id, (md_label_t){0}, sys->alloc);
            md_array_push(sys->instance.auth_id, (md_label_t){0}, sys->alloc);
            md_array_push(sys->instance.res_offset, (uint32_t)res_beg, sys->alloc);
            md_array_push(sys->instance.part_type_idx, -1, sys->alloc);
            md_array_push(sys->instance.mol_type_idx, mol_type[t], sys->alloc);
            sys->instance.count += 1;
            covered_res = (uint32_t)res_last + 1;
        }
        if (ok && sys->instance.count) {
            if (covered_res < num_res) {
                md_array_push(sys->instance.id, (md_label_t){0}, sys->alloc);
                md_array_push(sys->instance.auth_id, (md_label_t){0}, sys->alloc);
                md_array_push(sys->instance.res_offset, covered_res, sys->alloc);
                md_array_push(sys->instance.part_type_idx, -1, sys->alloc);
                md_array_push(sys->instance.mol_type_idx, -1, sys->alloc);
                sys->instance.count += 1;
            }
            md_array_push(sys->instance.res_offset, (uint32_t)num_res, sys->alloc);
        } else {
            md_array_free(sys->instance.id, sys->alloc);
            md_array_free(sys->instance.auth_id, sys->alloc);
            md_array_free(sys->instance.res_offset, sys->alloc);
            md_array_free(sys->instance.part_type_idx, sys->alloc);
            md_array_free(sys->instance.mol_type_idx, sys->alloc);
            md_molecule_type_data_free(&sys->instance.mol_type, sys->alloc);
            md_memset(&sys->instance, 0, sizeof(sys->instance));
        }
    }

    // ## Derived topology: inferred again, from the coordinates the system was inferred from, if it was inferred. A
    // system straight from its loader (a GRO file, then its topology) is left to its caller to infer, once, with the
    // topology's bonds (as md_topology_system_supplement)
    if (sys->derived_arena) md_system_infer(sys, &sys->reference, NULL);

    MD_LOG_INFO("Topology applied: %zu molecules covering %zu of %zu atoms, %zu bonds, %zu structures",
        num_instances, num_covered, atom_count, num_topology_bonds, md_system_molecule_count(sys));
    result = true;

done:
    md_temp_end(temp);
    return result;
}

bool md_itp_system_supplement_from_file(md_system_t* sys, md_str_t filename, const md_load_desc_t* desc) {
    (void)desc;
    MD_ASSERT(sys);
    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    md_itp_data_t data = {0};
    bool result = md_itp_data_parse_file(&data, filename, temp_arena) && md_itp_system_supplement(sys, &data);

    md_temp_end(temp);
    return result;
}
