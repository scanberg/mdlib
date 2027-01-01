#include <md_vlx_basis.h>

#include <md_element.h>

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_file.h>
#include <core/md_log.h>
#include <core/md_parse.h>
#include <core/md_reader.h>

#include <math.h>

// The normalization is that of VeloxChem's source code (https://github.com/VeloxChem/VeloxChem), which is released under the
// BSD-3-Clause license (ext/veloxchem/LICENSE)

#define MAX_L 6
static const char l_letter[MAX_L + 2] = "SPDFGHI";

typedef struct function_t {
    int      element;
    int      l;
    size_t   beg;       // Its first primitive
    int      count;
} function_t;

typedef struct basis_set_t {
    md_array(function_t) functions;     // In the order of the file, of the elements asked for
    md_array(double)     exponent;
    md_array(double)     coeff;
} basis_set_t;

// Of two primitives of an angular momentum with the same center, fab one by the sum of their exponents
static double overlap(double fab, double coeff, int l) {
    const double fab2 = fab * fab;
    const double ovl  = coeff * pow(MD_PI * fab, 1.5);
    switch (l) {
    case 0: return ovl;
    case 1: return 0.5 * fab * ovl;
    case 2: return 3.0 * fab2 * ovl;
    case 3: return 7.5 * fab2 * fab * ovl;
    case 4: return 420.0 * fab2 * fab2 * ovl;
    case 5: return 1890.0 * fab2 * fab2 * fab * ovl;
    case 6: return 41580.0 * fab2 * fab2 * fab2 * ovl;
    default: MD_ASSERT(false); return 0;
    }
}

// The coefficients of a file are of primitives which are each normalized: first to those of the primitives as they are, then such
// that the function is normalized
static void normalize(double* coeff, const double* exponent, int count, int l) {
    static const double factor[MAX_L + 1] = {
        0,
        2.0,
        1.15470053837925152902, // 2.0 / sqrt(3.0)
        1.03279555898864450271, // 4.0 / sqrt(15.0)
        0.19518001458970663587, // 2.0 / sqrt(105.0)
        0.13012000972647109058, // 4.0 / sqrt(945.0)
        0.03923265908909997910, // 4.0 / sqrt(10395.0)
    };
    if (count == 1) coeff[0] = 1.0;
    for (int i = 0; i < count; ++i) {
        coeff[i] *= pow(exponent[i] * (2.0 / MD_PI), 0.75);
        coeff[i] *= pow(factor[l] * exponent[i], (double)l * 0.5);
    }

    double sum = 0.0;
    for (int i = 0; i < count; ++i) {
        sum += overlap(1.0 / (exponent[i] + exponent[i]), coeff[i] * coeff[i], l);
        for (int j = i + 1; j < count; ++j) {
            sum += 2.0 * overlap(1.0 / (exponent[i] + exponent[j]), coeff[i] * coeff[j], l);
        }
    }
    const double scale = 1.0 / sqrt(sum);
    for (int i = 0; i < count; ++i) coeff[i] *= scale;
}

static bool basis_set_parse(basis_set_t* set, md_str_t str, const bool wanted[256], md_allocator_i* alloc) {
    md_reader_i reader = md_reader_from_str(str);
    md_str_t line, tok[4];
    size_t line_num = 0, num_elements = 0;
    int  element = 0;
    bool inside  = false;   // the functions of an element: what is outside of them is the name of the set and a checksum
    int  missing = 0;       // primitives of the last function
    while (md_reader_extract_line(&reader, &line)) {
        line_num += 1;
        const md_str_t whole = line;
        const size_t n = md_parse_next_tokens(tok, MD_COUNTOF(tok), &line);
        if (n == 0) continue;
        if (missing > 0) {
            if (n != 2 || !md_parse_is_float(tok[0]) || !md_parse_is_float(tok[1])) goto unexpected;
            missing -= 1;
            if (!wanted[element]) continue;
            md_array_push(set->exponent, md_parse_float(tok[0]), alloc);
            md_array_push(set->coeff,    md_parse_float(tok[1]), alloc);
            if (missing == 0) {
                const function_t* f = md_array_last(set->functions);
                normalize(set->coeff + f->beg, set->exponent + f->beg, f->count, f->l);
            }
        } else if (n == 2 && md_str_eq(tok[0], MD_STR_LIT("@ATOMBASIS"))) {
            // One of an element that is none is of no atom
            element = md_atomic_number_from_symbol(tok[1], true);
            inside  = true;
            num_elements += 1;
        } else if (!inside) {
            continue;
        } else if (md_str_eq(tok[0], MD_STR_LIT("@END"))) {
            inside = false;
        } else {
            int l = 0;
            while (l <= MAX_L && l_letter[l] != tok[0].ptr[0]) ++l;
            if (n > 3 || n < 2 || tok[0].len != 1 || l > MAX_L || !md_parse_is_int(tok[1])) goto unexpected;
            if (n == 3 && !md_str_eq(tok[2], MD_STR_LIT("1"))) goto unexpected;     // Several functions of the same primitives
            missing = (int)md_parse_int(tok[1]);
            if (missing <= 0) goto unexpected;
            if (wanted[element]) {
                const function_t f = { .element = element, .l = l, .beg = md_array_size(set->exponent), .count = missing };
                md_array_push(set->functions, f, alloc);
            }
        }
        continue;
    unexpected:
        MD_LOG_ERROR("Basis set: line %zu is not of a basis set of VeloxChem: '" MD_STR_FMT "'", line_num, MD_STR_ARG(whole));
        return false;
    }
    if (missing > 0 || num_elements == 0) {
        MD_LOG_ERROR("Basis set: %s", missing > 0 ? "it ends within a function" : "it is not a basis set of VeloxChem, there is no @ATOMBASIS in it");
        return false;
    }
    return true;
}

bool md_vlx_basis_init_from_str(md_gto_basis_t* basis, md_str_t str, const md_atomic_number_t* atomic_number, size_t num_atoms, md_allocator_i* alloc) {
    MD_ASSERT(basis);
    MD_ASSERT(atomic_number || num_atoms == 0);
    MD_ASSERT(alloc);
    md_memset(basis, 0, sizeof(*basis));

    bool wanted[256] = {0};
    for (size_t i = 0; i < num_atoms; ++i) wanted[atomic_number[i]] = true;
    wanted[0] = false;

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    basis_set_t set = {0};
    bool result = basis_set_parse(&set, str, wanted, md_temp_allocator(temp));
    const size_t num_functions = md_array_size(set.functions);

    bool found[256] = {0};
    for (size_t i = 0; i < num_functions; ++i) {
        const function_t* f = &set.functions[i];
        found[f->element] = true;
        if (result && f->l > MD_GTO_MAX_ANGULAR_MOMENTUM) {
            const md_str_t symbol = md_atomic_number_symbol((md_atomic_number_t)f->element);
            MD_LOG_ERROR("Basis set: it has %c functions for " MD_STR_FMT ", past the %c functions mdlib evaluates", l_letter[f->l], MD_STR_ARG(symbol), l_letter[MD_GTO_MAX_ANGULAR_MOMENTUM]);
            result = false;
        }
    }
    for (size_t i = 0; result && i < num_atoms; ++i) {
        if (found[atomic_number[i]]) continue;
        const md_str_t symbol = md_atomic_number_symbol(atomic_number[i]);
        MD_LOG_ERROR("Basis set: it has no functions for " MD_STR_FMT " (atom %zu, Z = %i)", MD_STR_ARG(symbol), i, (int)atomic_number[i]);
        result = false;
    }

    for (int l = 0; result && l <= MD_GTO_MAX_ANGULAR_MOMENTUM; ++l) {
        for (size_t a = 0; a < num_atoms; ++a) {
            for (size_t i = 0; i < num_functions; ++i) {
                const function_t* f = &set.functions[i];
                if (f->element != atomic_number[a] || f->l != l) continue;
                const md_gto_shell_t shell = {
                    .atom_idx         = (uint32_t)a,
                    .primitive_offset = basis->num_primitives,
                    .num_primitives   = (uint32_t)f->count,
                    .l                = (uint32_t)l,
                };
                md_array_push(basis->shells, shell, alloc);
                for (int k = 0; k < f->count; ++k) {
                    md_array_push(basis->alpha, (float)set.exponent[f->beg + k], alloc);
                    md_array_push(basis->coeff, (float)set.coeff[f->beg + k], alloc);
                }
                basis->num_shells     += 1;
                basis->num_primitives += (uint32_t)f->count;
            }
        }
    }
    md_temp_end(temp);
    return result;
}

bool md_vlx_basis_init_from_file(md_gto_basis_t* basis, md_str_t path, const md_atomic_number_t* atomic_number, size_t num_atoms, md_allocator_i* alloc) {
    MD_ASSERT(basis);
    MD_ASSERT(alloc);
    md_memset(basis, 0, sizeof(*basis));

    md_file_t file = {0};
    if (!md_file_open(&file, path, MD_FILE_READ)) {
        MD_LOG_ERROR("Basis set: '" MD_STR_FMT "' could not be opened", MD_STR_ARG(path));
        return false;
    }
    // Some are of a megabyte
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t size = (size_t)md_file_size(file);
    char* text = md_alloc(heap, size + 1);
    bool result = text && md_file_read(file, text, size) == size;
    md_file_close(&file);
    if (!result) {
        MD_LOG_ERROR("Basis set: '" MD_STR_FMT "' could not be read", MD_STR_ARG(path));
    } else {
        result = md_vlx_basis_init_from_str(basis, (md_str_t){ text, size }, atomic_number, num_atoms, alloc);
    }
    if (text) md_free(heap, text, size + 1);
    return result;
}

void md_vlx_basis_ao_rows(int* out_row, const md_gto_basis_t* basis) {
    MD_ASSERT(basis);
    MD_ASSERT(out_row || basis->num_shells == 0);
    int num[MAX_L + 1] = {0}, first[MAX_L + 1] = {0}, seen[MAX_L + 1] = {0};
    for (uint32_t i = 0; i < basis->num_shells; ++i) {
        MD_ASSERT(basis->shells[i].l <= MAX_L);
        num[basis->shells[i].l] += 1;
    }
    for (int l = 1; l <= MAX_L; ++l) first[l] = first[l - 1] + num[l - 1] * (int)md_gto_num_sph_ao((uint32_t)(l - 1));
    size_t ao = 0;
    for (uint32_t i = 0; i < basis->num_shells; ++i) {
        const uint32_t l = basis->shells[i].l;
        const uint32_t count = md_gto_num_sph_ao(l);
        for (uint32_t m = 0; m < count; ++m) out_row[ao++] = first[l] + (int)m * num[l] + seen[l];
        seen[l] += 1;
    }
}
