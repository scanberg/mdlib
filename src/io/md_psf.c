#include <md_psf.h>
#include <md_io.h>

#include <md_system.h>
#include <md_topology_build.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_file.h>
#include <core/md_parse.h>
#include <core/md_str.h>
#include <core/md_reader.h>
#include <core/md_hash.h>

#include <math.h>
#include <string.h>

static md_str_t psf_next_line(md_str_t* text) {
    md_str_t line;
    md_str_cut(&line, text, *text, md_str_find_char(*text, '\n'));
    if (line.len && line.ptr[line.len - 1] == '\r') line.len -= 1;
    return line;
}

static size_t psf_tokens(md_str_t* out, size_t cap, md_str_t line) {
    size_t n = 0, i = 0;
    while (i < line.len && n < cap) {
        while (i < line.len && (line.ptr[i] == ' ' || line.ptr[i] == '\t')) ++i;
        size_t j = i;
        while (j < line.len && line.ptr[j] != ' ' && line.ptr[j] != '\t') ++j;
        if (j > i) out[n++] = (md_str_t){line.ptr + i, j - i};
        i = j;
    }
    return n;
}

// A section header: "    3341 !NATOM", "    3365 !NBOND: bonds", "       2       0 !NGRP NST2". The first count, and
// the name after the '!' up to a ':' or a space.
static bool psf_section(md_str_t line, int64_t* out_count, md_str_t* out_name) {
    md_str_t head, name;
    if (!md_str_cut(&head, &name, line, md_str_find_char(line, '!'))) return false;
    head = md_str_trim(head);
    int64_t n = 0;
    if (head.len == 0 || md_parse_i64(&n, head) == 0 || n < 0) return false;
    
    size_t end = 0;
    while (end < name.len && name.ptr[end] != ':' && name.ptr[end] != ' ') ++end;
    *out_count = n;
    *out_name = md_str_substr(name, 0, end);
    return true;
}

static bool psf_is_header(md_str_t text) {
    // "PSF", possibly with flags; some writers put blank lines first
    while (text.len) {
        const md_str_t line = md_str_trim(psf_next_line(&text));
        if (md_str_empty(line)) continue;
        return md_str_begins_with(line, MD_STR_LIT("PSF")) && (line.len == 3 || line.ptr[3] == ' ' || line.ptr[3] == '\t');
    }
    return false;
}

bool md_psf_file_is_psf(md_str_t filename) {
    md_file_t file = {0};
    if (!md_file_open(&file, filename, MD_FILE_READ)) return false;
    char buf[512];
    const size_t len = md_file_read(file, buf, sizeof(buf));
    md_file_close(&file);
    return psf_is_header((md_str_t){buf, len});
}

size_t md_psf_file_atom_count(md_str_t filename) {
    md_file_t file = {0};
    if (!md_file_open(&file, filename, MD_FILE_READ)) return 0;
    // The title comes first and is short; !NATOM follows within the first block
    const size_t cap = 64 * 1024;
    char* buf = md_alloc(md_get_heap_allocator(), cap);
    const size_t len = md_file_read(file, buf, cap);
    md_file_close(&file);
    size_t result = 0;
    md_str_t text = {buf, len};
    if (psf_is_header(text)) {
        while (text.len) {
            int64_t n;
            md_str_t name;
            if (psf_section(psf_next_line(&text), &n, &name) && md_str_eq_cstr(name, "NATOM")) {
                result = (size_t)n;
                break;
            }
        }
    }
    md_free(md_get_heap_allocator(), buf, cap);
    return result;
}

// The header's flags: "PSF EXT CMAP XPLOR", "PSF NAMD"
static bool psf_has_flag(md_str_t text, const char* flag) {
    while (text.len) {
        const md_str_t line = md_str_trim(psf_next_line(&text));
        if (md_str_empty(line)) continue;
        md_str_t tok[16];
        const size_t n = psf_tokens(tok, MD_COUNTOF(tok), line);
        for (size_t i = 1; i < n; ++i) {
            if (md_str_eq_cstr(tok[i], flag)) return true;
        }
        return false;
    }
    return false;
}

// The fields of an atom line: id segment residue resname name, then type charge mass and whatever a flavour adds
typedef struct psf_atom_fields_t {
    md_str_t id, seg, resid, resname, name, type, charge, mass;
} psf_atom_fields_t;

static bool psf_blank(md_str_t line, size_t col) {
    return col >= line.len || line.ptr[col] == ' ' || line.ptr[col] == '\t';
}

// The atom line as CHARMM writes it, in columns: (I8,1X,A4,1X,A4,1X,A4,1X,A4,1X,...) or with EXT (I10,1X,A8,1X,A8,1X,
// A8,1X,A8,1X,...), which VMD and ParmEd keep to as well. The type, charge and mass after the name are taken as
// words: the type is 4 or 6 wide and the numbers are in different columns from writer to writer, but none of them
// is ever blank. False when the line is not laid out so (a blank between the columns, the id a number).
static bool psf_atom_columns(psf_atom_fields_t* f, md_str_t line, bool ext) {
    const size_t id_w = ext ? 10 : 8;
    const size_t w    = ext ? 8 : 4;
    const size_t name_end = id_w + 4 * (w + 1);
    if (line.len <= name_end) return false;
    for (size_t k = 0; k < 4; ++k) {
        if (!psf_blank(line, id_w + k * (w + 1))) return false;
    }
    if (!psf_blank(line, name_end)) return false;
    f->id      = md_str_trim(md_str_substr(line, 0, id_w));
    f->seg     = md_str_trim(md_str_substr(line, id_w + 1, w));
    f->resid   = md_str_trim(md_str_substr(line, id_w + 1 + (w + 1), w));
    f->resname = md_str_trim(md_str_substr(line, id_w + 1 + 2 * (w + 1), w));
    f->name    = md_str_trim(md_str_substr(line, id_w + 1 + 3 * (w + 1), w));
    md_str_t tok[3];
    if (psf_tokens(tok, 3, md_str_substr(line, name_end, SIZE_MAX)) != 3) return false;
    f->type = tok[0]; f->charge = tok[1]; f->mass = tok[2];
    int64_t id;
    return !md_str_empty(f->id) && md_parse_i64(&id, f->id) == f->id.len && !md_str_empty(f->resid) && !md_str_empty(f->resname) && !md_str_empty(f->name);
}

// The atom line as words: NAMD's format, and any writer that does not keep to the columns. A blank segment cannot
// be told apart here, so the columns are tried first.
static bool psf_atom_words(psf_atom_fields_t* f, md_str_t line) {
    md_str_t tok[8];
    if (psf_tokens(tok, MD_COUNTOF(tok), line) < 8) return false;
    f->id = tok[0]; f->seg = tok[1]; f->resid = tok[2]; f->resname = tok[3];
    f->name = tok[4]; f->type = tok[5]; f->charge = tok[6]; f->mass = tok[7];
    return true;
}

typedef struct psf_data_t {
    size_t num_atoms;
    md_str_t*  atom_name;
    md_str_t*  atom_type;
    double* charge;
    double* mass;
    md_array(md_str_t)    res_name;
    md_array(uint32_t) res_offset;
    md_array(int64_t)  res_number;
    md_array(md_str_t)    res_chain;
    md_array(md_atom_pair_t) bonds;
    md_str_t title;
} psf_data_t;

// The strings of the atoms and residues (names, types, residue names, segments), each kept once: a few hundred
// different ones in a file of millions of atoms. The lines they are read from do not outlive the reader's buffer.
typedef struct psf_strings_t {
    md_hashmap32_t map;                 // hash -> index into str
    md_array(md_str_t) str;
    md_allocator_i* alloc;
} psf_strings_t;

static md_str_t psf_intern(psf_strings_t* s, md_str_t str) {
    uint64_t key = (md_hash64(str.ptr, str.len, 0) >> 2) | 1;     // below the hashmap's reserved keys
    for (;;) {
        const uint32_t* idx = md_hashmap_get(&s->map, key);
        if (!idx) break;
        if (md_str_eq(s->str[*idx], str)) return s->str[*idx];
        key += 2;   // another string of the same hash: the next key
    }
    char* mem = str.len ? md_alloc(s->alloc, str.len) : NULL;
    if (str.len) memcpy(mem, str.ptr, str.len);
    const md_str_t copy = {mem, str.len};
    md_hashmap_add(&s->map, key, (uint32_t)md_array_size(s->str));
    md_array_push(s->str, copy, s->alloc);
    return copy;
}

// Read a line at a time from the file (md_file_reader): the text is never held whole, only what is kept of it
static bool psf_read(psf_data_t* d, md_str_t path, md_allocator_i* alloc) {
    md_memset(d, 0, sizeof(*d));
    md_file_reader_t fr;
    if (!md_file_reader_open(&fr, path, MD_MEGABYTES(1), alloc)) {
        MD_LOG_ERROR("PSF: could not open '" MD_STR_FMT "'", MD_STR_ARG(path));
        return false;
    }
    md_reader_i* r = &fr.r;
    psf_strings_t strings = { .map = { .allocator = alloc }, .alloc = alloc };
    bool ok = false;
    bool have_atoms = false;
    md_str_t line;

    // The header: "PSF", possibly with flags; some writers put blank lines first. EXT widens the columns of the
    // atoms; NAMD's are words of any width.
    bool header = false, ext = false, namd = false;
    while (md_reader_extract_line(r, &line)) {
        md_str_t h = md_str_trim(line);
        if (md_str_empty(h)) continue;
        header = psf_is_header(h);
        if (header) { ext = psf_has_flag(h, "EXT"); namd = psf_has_flag(h, "NAMD"); }
        break;
    }
    if (!header) {
        MD_LOG_ERROR("PSF: '" MD_STR_FMT "' does not start with 'PSF'", MD_STR_ARG(path));
        goto done;
    }

    while (md_reader_extract_line(r, &line)) {
        int64_t count;
        md_str_t name;
        if (!psf_section(line, &count, &name)) continue;

        if (md_str_eq_cstr(name, "NTITLE")) {
            md_array(char) title = NULL;
            for (int64_t i = 0; i < count && md_reader_extract_line(r, &line); ++i) {
                if (i) md_array_push(title, '\n', alloc);
                md_array_push_array(title, line.ptr, line.len, alloc);
            }
            d->title = md_str_trim((md_str_t){title, md_array_size(title)});
        } else if (md_str_eq_cstr(name, "NATOM")) {
            if (count <= 0 || count > INT32_MAX) {
                MD_LOG_ERROR("PSF: '" MD_STR_FMT "' has %lld atoms", MD_STR_ARG(path), (long long)count);
                goto done;
            }
            const size_t N = (size_t)count;
            d->num_atoms = N;
            d->atom_name = md_alloc(alloc, N * sizeof(md_str_t));
            d->atom_type = md_alloc(alloc, N * sizeof(md_str_t));
            d->charge    = md_alloc(alloc, N * sizeof(double));
            d->mass      = md_alloc(alloc, N * sizeof(double));
            md_str_t prev_seg = {0}, prev_resname = {0};
            char prev_resid[32];
            size_t prev_resid_len = SIZE_MAX;
            for (size_t i = 0; i < N; ++i) {
                if (!md_reader_extract_line(r, &line)) {
                    MD_LOG_ERROR("PSF: '" MD_STR_FMT "' ends within its atoms", MD_STR_ARG(path));
                    goto done;
                }
                psf_atom_fields_t f;
                int64_t id = 0;
                const bool fields = (!namd && psf_atom_columns(&f, line, ext)) || psf_atom_words(&f, line);
                if (!fields || md_parse_i64(&id, f.id) != f.id.len ||
                    md_parse_f64(&d->charge[i], f.charge) != f.charge.len || md_parse_f64(&d->mass[i], f.mass) != f.mass.len) {
                    MD_LOG_ERROR("PSF: atom %zu of '" MD_STR_FMT "' is not 'id segment residue resname name type charge mass'", i + 1, MD_STR_ARG(path));
                    goto done;
                }
                if (id != (int64_t)i + 1) {
                    MD_LOG_ERROR("PSF: the atoms of '" MD_STR_FMT "' are not numbered 1, 2, 3, ... (atom %zu is %lld)", MD_STR_ARG(path), i + 1, (long long)id);
                    goto done;
                }
                const md_str_t seg = psf_intern(&strings, f.seg), resname = psf_intern(&strings, f.resname);
                const bool same_resid = f.resid.len == prev_resid_len && memcmp(f.resid.ptr, prev_resid, f.resid.len) == 0;
                if (i == 0 || seg.ptr != prev_seg.ptr || resname.ptr != prev_resname.ptr || !same_resid) {
                    int64_t number = 0;
                    md_parse_i64(&number, f.resid);   // an insertion code may follow: 52A
                    md_array_push(d->res_offset, (uint32_t)i, alloc);
                    md_array_push(d->res_name, resname, alloc);
                    md_array_push(d->res_number, number, alloc);
                    md_array_push(d->res_chain, seg, alloc);
                    prev_seg = seg; prev_resname = resname;
                    prev_resid_len = MD_MIN(f.resid.len, sizeof(prev_resid));
                    memcpy(prev_resid, f.resid.ptr, prev_resid_len);
                    if (f.resid.len > sizeof(prev_resid)) prev_resid_len = SIZE_MAX;     // too long to keep: a residue of its own
                }
                d->atom_name[i] = psf_intern(&strings, f.name);
                d->atom_type[i] = psf_intern(&strings, f.type);
            }
            md_array_push(d->res_offset, (uint32_t)N, alloc);
            have_atoms = true;
        } else if (md_str_eq_cstr(name, "NBOND")) {
            if (!have_atoms) break;
            md_array_ensure(d->bonds, (size_t)count, alloc);
            int64_t pending = -1;
            int64_t read = 0;
            while (read < 2 * count && md_reader_extract_line(r, &line)) {
                md_str_t tok[16];
                const size_t n = psf_tokens(tok, MD_COUNTOF(tok), line);
                for (size_t k = 0; k < n; ++k) {
                    int64_t v = 0;
                    if (md_parse_i64(&v, tok[k]) != tok[k].len || v < 1 || v > (int64_t)d->num_atoms) {
                        MD_LOG_ERROR("PSF: '" MD_STR_FMT "' has a bond to an atom that is not there", MD_STR_ARG(path));
                        goto done;
                    }
                    read += 1;
                    if (pending < 0) {
                        pending = v - 1;
                    } else {
                        if (pending != v - 1) {
                            const md_atom_pair_t pair = {{ (md_atom_idx_t)pending, (md_atom_idx_t)(v - 1) }};
                            md_array_push(d->bonds, pair, alloc);
                        }
                        pending = -1;
                    }
                }
            }
            break;  // nothing after the bonds is read
        }
    }
    if (!have_atoms) {
        MD_LOG_ERROR("PSF: '" MD_STR_FMT "' has no !NATOM section", MD_STR_ARG(path));
        goto done;
    }
    ok = true;
done:
    md_file_reader_close(&fr);
    return ok;
}

static md_topology_desc_t psf_desc(const psf_data_t* d) {
    return (md_topology_desc_t){
        .format         = "PSF",
        .num_atoms      = d->num_atoms,
        .atom_name      = md_str_source(d->atom_name, d->num_atoms),
        .atom_type      = md_str_source(d->atom_type, d->num_atoms),
        .mass           = d->mass,
        .charge         = d->charge,
        .res_name       = md_str_source(d->res_name, md_array_size(d->res_name)),
        .res_offset     = d->res_offset,
        .res_number     = d->res_number,
        .res_chain      = md_str_source(d->res_chain, md_array_size(d->res_chain)),
        .num_bonds      = md_array_size(d->bonds),
        .bonds          = d->bonds,
        .bonds_complete = true,
        .title          = d->title,
    };
}

bool md_psf_system_init_from_file(md_system_t* sys, md_system_state_t* state, md_str_t filename, const md_load_desc_t* desc) {
    (void)desc;
    MD_ASSERT(sys);
    MD_ASSERT(state);
    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    psf_data_t d;
    bool result = psf_read(&d, filename, md_temp_allocator(temp));
    if (result) {
        const md_topology_desc_t topo_desc = psf_desc(&d);
        result = md_system_state_init(state, 0) && md_topology_system_init(sys, &topo_desc);
    }
    md_temp_end(temp);
    return result;
}

bool md_psf_system_supplement_from_file(md_system_t* sys, md_str_t filename, const md_load_desc_t* desc) {
    (void)desc;
    MD_ASSERT(sys);
    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    psf_data_t d;
    bool result = psf_read(&d, filename, md_temp_allocator(temp));
    if (result) {
        const md_topology_desc_t topo_desc = psf_desc(&d);
        result = md_topology_system_supplement(sys, &topo_desc, filename);
    }
    md_temp_end(temp);
    return result;
}
