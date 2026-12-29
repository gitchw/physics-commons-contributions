// On Win64 only, the python-flint 0.9.0 wheel distributes the FLINT 3.6.0
// DLL without headers. Declarations for this subset of its exported C API.
// Linux builds use the normal installed header, not this file.
#pragma once
#include <cstdint>
constexpr int ARF_RND_DOWN=0;
using slong = long long;
using limb = unsigned long long;
union Mantissa { limb words[2]; struct { slong alloc; limb* data; } heap; };
struct arf_struct { slong exp, size; Mantissa d; };
struct mag_struct { slong exp; limb man; };
struct arb_struct { arf_struct mid; mag_struct rad; };
using arb_ptr = arb_struct*;
using arb_srcptr = const arb_struct*;
static_assert(sizeof(arb_struct)==48 && sizeof(void*)==8,"FLINT Win64 ABI");
extern "C" {
void arb_init(arb_ptr);
void arb_clear(arb_ptr);
arb_ptr _arb_vec_init(slong);
void _arb_vec_clear(arb_ptr, slong);
void arb_zero(arb_ptr);
void arb_set(arb_ptr,arb_srcptr);
void arb_set_si(arb_ptr,slong);
void arb_set_d(arb_ptr,double);
int arb_set_str(arb_ptr,const char*,slong);
char* arb_get_str(arb_srcptr,slong,limb);
void flint_free(void*);
int arb_is_finite(arb_srcptr);
int arb_lt(arb_srcptr,arb_srcptr);
void arb_abs(arb_ptr,arb_srcptr);
void arb_get_rad_arb(arb_ptr,arb_srcptr);
void arb_get_mid_arb(arb_ptr,arb_srcptr);
void arb_neg(arb_ptr,arb_srcptr);
void arb_min(arb_ptr,arb_srcptr,arb_srcptr,slong);
void arb_max(arb_ptr,arb_srcptr,arb_srcptr,slong);
void arb_add(arb_ptr,arb_srcptr,arb_srcptr,slong);
void arb_sub(arb_ptr,arb_srcptr,arb_srcptr,slong);
void arb_mul(arb_ptr,arb_srcptr,arb_srcptr,slong);
void arb_div(arb_ptr,arb_srcptr,arb_srcptr,slong);
void arb_mul_si(arb_ptr,arb_srcptr,slong,slong);
void arb_div_si(arb_ptr,arb_srcptr,slong,slong);
void arb_sqrt(arb_ptr,arb_srcptr,slong);
void arb_dot(arb_ptr,arb_srcptr,int,arb_srcptr,slong,arb_srcptr,slong,slong,slong);
void arb_add_error(arb_ptr,arb_srcptr);
double arf_get_d(const arf_struct*,int);
}
