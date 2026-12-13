# cmake -DLIST=<file of paths, one per line> -DOUT=<header> -DNAME=<macro> -P HashSources.cmake
# Writes '#define NAME 0x<64 bits of the SHA-1 of the files' contents>ull' to OUT, touched only when it changes: what is
# inferred of a system, for the caches of it (md_infer_cache.c), changes with these sources and only with them.
file(STRINGS "${LIST}" _files)
set(_all "")
foreach(_f ${_files})
  file(SHA1 "${_f}" _h)
  string(APPEND _all "${_h}")
endforeach()
string(SHA1 _hash "${_all}")
string(SUBSTRING "${_hash}" 0 16 _hash)
set(_text "#pragma once\n#define ${NAME} 0x${_hash}ull\n")
if (EXISTS "${OUT}")
  file(READ "${OUT}" _old)
  if ("${_old}" STREQUAL "${_text}")
    return()
  endif()
endif()
file(WRITE "${OUT}" "${_text}")
