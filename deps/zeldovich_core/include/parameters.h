#pragma once

#include <cstddef>
#include <filesystem>

#include "ParseHeader.hh"

namespace fs = std::filesystem;

// Distinct from Abacus::Parameters (src/include/Parameters.cpp) when IC-embed links both.
class ZeldovichParameters : public ParseHeader {
    // This is where we're going to stick all of the control parameters.
    // It is responsible for being able to load from an input param file
    // and to write an output header.
public:
    double boxsize;   // Units for the simulation box
    double Pk_scale;  // A rescaling in case the simulation units
    // are different from the P(k) input file units
    int64_t ppd;  // The size of the simulation grid to generate
    int cpd;
    int grid_x;       // Computed MPI grid in x
    int num_z_ranks;  // ZD_NumZRanks: Zeldovich MPI grid along z
    int abacus_num_z_ranks;  // Abacus NumZRanks (no ZD_ prefix): z-dimension ranks in Abacus 2D decomposition
    long long int np;
    // Legacy zeldovich-PLT v1 tuning (ZD_NumBlock). Optional in param files;
    // ignored when ZD_Version = 2 (all zeldovich-MPI / hermitian runs).
    int numblock;
    double separation;   // boxsize/ppd
    double fundamental;  // 2*PI/boxsize
    double nyquist;      // PI/separation
    double k_cutoff;     // the wavenumber above which to not input any power, expressed
                      // such that k_max = k_nyquist/k_cutoff.  2 = half nyquist, etc.
    int qdensity;     // If 1, output the density. If 2, output *just* the density (no
                      // displacements)
    int qascii;       // If non-zero, output in ASCII
    int qoneslab;     // If >=0, only output this z slab.
    int seed;         // Random number seed
    double Pk_norm;   // The scale to normalize P(k) at, in simulation units!
    double Pk_sigma;  // The normalization at that scale, at the initial redshift!
    double Pk_sigma_ratio;  // An alternative to Pk_sigma: a ratio by which to
                            // normalize, instead of a target amplitude
    double f_cluster;       // The fraction of the matter that is clustering.  Usually 1
                            // without neutrinos, and 1 - Omega_Smooth/Omega_M with.
    double Pk_smooth;       // The scale to smooth P(k) at, in simulation units!
    int qPk_fix_to_mean;    // Don't draw the mode amplitude from a Gaussian; use
                            // sqrt(P(k)) instead.
    fs::path Pk_filename;  // The file name for the P(k) input
    double Pk_powerlaw_index;  // The power law index n for a pure power law P(k) ~ k^n
    fs::path output_dir;     // The file name for the Output
    fs::path local_wisdom_dir;  // Per-rank local FFTW wisdom directory (e.g. /dev/shm/Abacus_wisdom)
    fs::path density_filename;  // The file name for a density file output
    double z_initial;
    HeaderStream *inputstream;  // Header stream from which the parameters were read.
                                // After instantiation, points to end of header so
                                // binary data could potentially be read

    int qonemode;     // If non-zero, only use the mode given by one_mode
    std::vector<int> one_mode;  // Contains one k-vector to select

    int qPLT;  // If non-zero, use the Particle Linear Theory modes read from a file
    fs::path PLT_filename;  // file containing PLT eigenmodes
    int qPLTrescale;  // If non-zero, rescale the initial amplitudes to match continuum
                      // linear theory at PLT_target_z
    double PLT_target_z;  // The target redshift for the PLT rescaling

    double f_NL;     // ZD_f_NL. Never applied in zeldovich-MPI: a record of the f_NL (any shape)
                     // already baked into the ZD_WhiteNoise noise. Legacy zeldovich-PLT applies it
                     // as the local phi^2(x) prefactor.
    double f_NL_local, f_NL_equil, f_NL_orthoCMB, f_NL_orthoLSS;  // ZD_f_NL_<shape>: records which
                     // shape the noise carries (metadata only; the file is named by ZD_WhiteNoise)
    double n_s;      // Spectral index of the primordial power (only used for f_NL)
    double Omega_M;  // Omega_M at z=0 (only used for f_NL)

    std::string ICFormat;  // Abacus's expected input format (i.e. our output format)

    int AllowDirectIO;  // If -DDIRECTIO, need to know if we're on a AllowDirectIO

    // Version of the algorithm for getting modes from RNG
    // This directly impacts the phases you get out.
    // Use version = 2 unless you need backwards compatibility with old ICs,
    // in which case use version = 1 (requires ZD_NumBlock; phases depend on it)
    int version;

    int CornerModes;  // fill modes k > k_Ny. Default: 0.

    // External unit white noise, replacing the RNG draw: D = sqrt(P(k)) * w.
    fs::path white_noise_stem;       // ZD_WhiteNoise: absolute path stem, files <stem>_y.<y>, y = 0..N0/2;
                                     // "" (default) = draw from the RNG with ZD_Seed
    std::string white_noise_layout;  // ZD_WhiteNoiseLayout: "zfast" (z fastest, e.g. monofonIC) or
                                     // "xfast" (x fastest, e.g. the PNG noise generator); N0 >= N either way
    // Removed keys, kept only to stop with a pointer to their replacements if a par2 still sets them.
    fs::path old_white_noise_dir;    // ZD_WhiteNoiseDirectory
    std::string old_white_noise_layout, old_white_noise_name;  // ZD_white_noise_layout, ZD_white_noise_name

    // Every ZD_* key this parser knows (filled by the installscalar/installvector wrappers below).
    // A ZD_* key in the parameter file that is not in this set is a typo: setup() stops on it.
    std::vector<std::string> known_zd_keys;
    template <typename T>
    void installscalar(const std::string &name, T &var, bool must_define) {
        if (name.rfind("ZD_", 0) == 0) known_zd_keys.push_back(name);
        ParseHeader::installscalar(name, var, must_define);
    }
    template <typename T>
    void installvector(const std::string &name, std::vector<T> &var, bool must_define, size_t maxlen = 1024) {
        if (name.rfind("ZD_", 0) == 0) known_zd_keys.push_back(name);
        ParseHeader::installvector(name, var, must_define, maxlen);
    }

    int setup();
    // Check against the defaults; complain if something is missing.
    // Setup the other variables
    void print(FILE *fp);
    // Write a suitable header into the output file
    //
    ZeldovichParameters(const fs::path &inputfile);
    ZeldovichParameters(const char *header_bytes, size_t header_len, const fs::path &source_name);
    ~ZeldovichParameters();

    void register_vars(void);

private:
    void set_defaults(void);
    void initialize_from_stream(HeaderStream *stream);
};
