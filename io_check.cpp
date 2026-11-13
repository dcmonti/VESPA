#include "io_check.hpp"

#include <htslib/bgzf.h>

bool bgzf_failed(const samFile *f) {
  return f != nullptr && f->is_bgzf && f->fp.bgzf != nullptr &&
         f->fp.bgzf->errcode != 0;
}
