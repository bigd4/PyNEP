// One warp per central atom. Tile the candidate images, then visit accepted
// neighbours in input order. There is no fixed limit on the neighbour count.
// Constants, find_fn, find_fc, accumulate_s and find_q come from the pinned
// GPUMD header, promoted to double before compilation (see _source.py).
constexpr int WARP_SIZE_NEP = 32;
constexpr int PAIRS = NT * NT;
constexpr int CHANNELS = NR > NA ? NR : NA;
constexpr int ND = NR + NA * NL;
constexpr int WIDTH = NH * (ND + 2);

__device__ __forceinline__ double wrap_nep(double x) {
    if (x > 0.5) return x - ceil(x - 0.5);
    if (x < -0.5) return x + ceil(-0.5 - x);
    return x;
}

__device__ __forceinline__ double dot_nep(const double* m, double x, double y, double z) {
    return m[0]*x + m[1]*y + m[2]*z;
}

struct PairNEP {
    double dx, dy, dz, r;
    double radial[KR < 2 ? 2 : KR];
    double angular[KA < 2 ? 2 : KA];
    int type;
};

extern "C" __global__ void descriptors(
    const double* pos, const int* types, const int* frames, const int* metadata,
    const double* geometry, const double* c, const double* scaler,
    const double rr, const double ra, const int n, double* result, int* invalid)
{
    int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    int i = blockIdx.x * WARPS + warp;
    if (i >= n) return;
    const int f = frames[i];
    const int *meta = metadata + 5LL * f;
    const int first = meta[0], count = meta[1];
    const int nb = meta[3], nc = meta[4], images = meta[2] * nb * nc;
    const double *h = geometry + 27LL*f, *box = h+9, *inv = h+18;
    const double x0 = pos[3*i], y0 = pos[3*i+1], z0 = pos[3*i+2];
    const int center = types[i] * NT;
    __shared__ PairNEP tiles[WARPS][WARP_SIZE_NEP];
    PairNEP* tile = tiles[warp];
    double radial = 0.0;
    double sums[LMAX * (LMAX + 2)] = {};
    for (int base = 0; base < count * images; base += 32) {
        const int p = base + lane;
        const int j = first + p / images;
        int image = p % images;
        bool active = false;
        if (p < count * images && (j != i || image != 0)) {
            const int a = image / (nb*nc), b = (image / nc) % nb, d = image % nc;
            const double x = pos[3*j  ] + dot_nep(h,   a,b,d) - x0;
            const double y = pos[3*j+1] + dot_nep(h+3, a,b,d) - y0;
            const double z = pos[3*j+2] + dot_nep(h+6, a,b,d) - z0;
            const double u = wrap_nep(dot_nep(inv,   x,y,z));
            const double v = wrap_nep(dot_nep(inv+3, x,y,z));
            const double w = wrap_nep(dot_nep(inv+6, x,y,z));
            const double dx = dot_nep(box,   u,v,w);
            const double dy = dot_nep(box+3, u,v,w);
            const double dz = dot_nep(box+6, u,v,w);
            const double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 == 0.0) atomicExch(invalid, 1);
            active = r2 > 0.0 && (r2 < rr*rr || r2 < ra*ra);
            if (active) {
                double r = sqrt(r2), fc;
                PairNEP& t = tile[lane];
                t.dx = dx; t.dy = dy; t.dz = dz; t.r = r; t.type = center + types[j];
                find_fc(rr, 1.0/rr, r, fc);
                find_fn(KR - 1, 1.0/rr, r, fc, t.radial);
                if (!SAME_BASIS) {
                    find_fc(ra, 1.0/ra, r, fc);
                    find_fn(KA - 1, 1.0/ra, r, fc, t.angular);
                }
            }
        }
        unsigned mask = __ballot_sync(0xffffffffu, active);
        __syncwarp();
        if (lane < CHANNELS) {
            while (mask) {
                const PairNEP& t = tile[__ffs(mask) - 1];
                mask &= mask - 1;
                if (lane < NR) {
                    double gn = 0.;
                    #pragma unroll
                    for (int k=0; k<KR; ++k)
                        gn += t.radial[k] * c[(lane*KR + k)*PAIRS + t.type];
                    radial += gn;
                }
                if (lane < NA && t.r < ra) {
                    const double* basis = SAME_BASIS ? t.radial : t.angular;
                    double gn = 0.;
                    #pragma unroll
                    for (int k=0; k<KA; ++k)
                        gn += basis[k] * c[(NR*KR + lane*KA + k)*PAIRS + t.type];
                    accumulate_s(LMAX, t.r, t.dx, t.dy, t.dz, gn, sums);
                }
            }
        }
        __syncwarp();
    }
    double* q = result + (long long)i * ND;
    if (lane < NR) q[lane] = radial * scaler[lane];
    if (lane < NA) {
        double invs[NL];
        find_q(LMAX, NL, 1, 0, sums, invs);
        #pragma unroll
        for (int l=0; l<NL; ++l) {
            int k = NR + l*NA + lane;
            q[k] = invs[l] * scaler[k];
        }
    }
}

// Each block computes one atom's derivatives in PyNEP's neuron-major order.
extern "C" __global__ void projection(
    const double* q, const double* model, const int* types, double* out)
{
    int i = blockIdx.x, thread = threadIdx.x;
    const double* theta = model + (SEPARATE_ANN ? types[i] * WIDTH : 0);
    __shared__ double desc[ND], response[NH], slope[NH];
    if (thread < ND) desc[thread] = q[(long long)i*ND + thread];
    __syncthreads();
    if (thread < NH) {
        double h = 0.;
        for (int d=0; d<ND; ++d) h += theta[ND*thread+d] * desc[d];
        double t = tanh(h-theta[ND*NH+thread]);
        response[thread] = t;
        slope[thread] = 1. - t*t;
    }
    __syncthreads();
    for (int k=thread; k<WIDTH; k+=blockDim.x) {
        int j = k/(ND+2), d = k%(ND+2);
        double w = theta[(ND+1)*NH+j];
        out[(long long)i*WIDTH+k] = d<ND ? slope[j]*desc[d]*w :
                                    d==ND ? -slope[j]*w : response[j];
    }
}
