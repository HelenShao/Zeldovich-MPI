#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <cctype>

#include "parameters.h"
#include "zeldovich.h"
#include "zeldovich_log.h"

// Write a suitable header into the output file
ZeldovichParameters::ZeldovichParameters(const fs::path &inputfile) {
    initialize_from_stream(new HeaderStream(inputfile));
}

ZeldovichParameters::ZeldovichParameters(const char *header_bytes, size_t header_len, const fs::path &source_name) {
    initialize_from_stream(new HeaderStream(header_bytes, header_len, source_name));
}

void ZeldovichParameters::set_defaults(void) {
    ppd             = 0;       // Illegal
    numblock        = 0;       // unset; required only for ZD_Version = 1
    boxsize         = 0;       // Illegal
    Pk_scale        = 1;       // Legal default
    grid_x          = 0;       // Computed at runtime from MPI size and NumZRanks
    num_z_ranks     = 0;       // Legacy ZD_NumZRanks; optional, unused by zeldovich-MPI grid
    abacus_num_z_ranks = 1;    // Abacus NumZRanks; optional, default 1 as in Abacus (1D decomposition)
    qdensity        = 0;       // Legal default
    qascii          = 0;       // Legal default
    qoneslab        = -1;      // Legal default
    Pk_norm         = 0;       // Legal default: Don't renormalize the power spectrum
    Pk_sigma        = 0;       // Legal default, but you probably don't want this!
    Pk_sigma_ratio  = 0;       // Legal default
    f_cluster       = 1;       // Legal default
    Pk_smooth       = 0;       // Legal default
    qPk_fix_to_mean = 0;       // Legal default
    seed            = 0;       // Legal default
    Pk_filename = "";   // Must specify Pk file or power law
    Pk_powerlaw_index = 1000;  // Must specify Pk file or power law
    density_filename = "density{:d}";  // Legal default
    local_wisdom_dir = "/dev/shm/Abacus_wisdom";
    qonemode = 0;                           // Legal default
    one_mode = {0, 0, 0};   // Legal default
    qPLT = 0;                               // Legal default
    PLT_filename = "";               // Legal default
    qPLTrescale  = 0;                       // Legal default
    PLT_target_z = 0.;                      // Legal default, probably don't want!
    f_NL         = 0.;     // Legal default; no primordial non-Gaussianity
    k_cutoff     = 1.;     // Legal default (corresponds to k_nyquist)
    ICFormat = "";  // Illegal default
    AllowDirectIO = 0;     // Legal default for most cases
    version       = -1;  // All new ICs should use verison 2 (default), but version 1 is
                         // available for backwards compatibility
    CornerModes = 0;     // Legal default (no corner modes)
    white_noise_stem   = "";  // Legal default: draw the Gaussian field from the RNG (ZD_Seed)
    white_noise_layout = "";  // Required when ZD_WhiteNoise is set
    old_white_noise_dir = ""; old_white_noise_layout = ""; old_white_noise_name = "";  // removed keys
    f_NL_local = f_NL_equil = f_NL_orthoCMB = f_NL_orthoLSS = 0.;  // Legal default: no shape
    n_s         = 1;     // Legal default (only used for f_NL)
    Omega_M     = 1.0;   // Legal default (only used for f_NL)
}

void ZeldovichParameters::initialize_from_stream(HeaderStream *stream) {
    assert(stream != nullptr);

    // Set default values first
    set_defaults();

    // Read the parameter file values
    register_vars();
    inputstream = stream;
    ReadHeader(*inputstream);

    // The parser ignores keys it does not know, so a misspelled ZD_* key would silently fall back to a
    // default (for ZD_WhiteNoise: random phases from ZD_Seed). Every ZD_* key belongs to this parser,
    // apart from the few that only Abacus's launcher reads; anything else is a typo.
    {
        static const char *abacus_only_zd_keys[] = {"ZD_Pk_file_redshift", "ZD_cmd", "ZD_mpirun_cmd"};
        std::string text(inputstream->buffer, inputstream->bufferlength);
        std::istringstream lines(text);
        std::string line;
        int nbad = 0;
        while (std::getline(lines, line)) {
            size_t i = line.find_first_not_of(" \t");
            if (i == std::string::npos || line.compare(i, 3, "ZD_") != 0) continue;
            size_t j = i;
            while (j < line.size() && (std::isalnum((unsigned char)line[j]) || line[j] == '_')) j++;
            const std::string key = line.substr(i, j - i);
            bool known = std::find(known_zd_keys.begin(), known_zd_keys.end(), key) != known_zd_keys.end();
            for (const char *k : abacus_only_zd_keys) known = known || key == k;
            if (!known) {
                ZD_ERR("Unknown parameter {:s} (not a zeldovich-MPI ZD_* key; a typo?)\n", key);
                nbad++;
            }
        }
        if (nbad) exit(1);
    }

    // Check the validity and compute derived quantities
    int status = setup();
    if (status) {
        std::cout << "Invalid Parameters given \n";
        exit(1);
    }
}

ZeldovichParameters::~ZeldovichParameters() { inputstream->Close(); delete inputstream;}

void ZeldovichParameters::register_vars(void) {
    installscalar("BoxSize", boxsize, MUST_DEFINE);
    installscalar("ZD_Pk_scale", Pk_scale, MUST_DEFINE);
    installscalar("NP", np, MUST_DEFINE);
    // Legacy zeldovich-PLT v1 only. Optional: old par files may still set it;
    // zeldovich-MPI (ZD_Version = 2) ignores the value.
    installscalar("ZD_NumBlock", numblock, DONT_CARE);
    installscalar("CPD", cpd, MUST_DEFINE);
    // Legacy name; grid topology uses NumZRanks (abacus_num_z_ranks). Old par files may still set it.
    installscalar("ZD_NumZRanks", num_z_ranks, DONT_CARE);
    installscalar("NumZRanks", abacus_num_z_ranks, DONT_CARE);
    installscalar("ZD_qdensity", qdensity, DONT_CARE);
    installscalar("ZD_qoneslab", qoneslab, DONT_CARE);
    installscalar("ZD_Seed", seed, MUST_DEFINE);
    installscalar("ZD_Pk_norm", Pk_norm, MUST_DEFINE);
    installscalar("ZD_Pk_sigma", Pk_sigma, DONT_CARE);
    installscalar("ZD_Pk_sigma_ratio", Pk_sigma_ratio, DONT_CARE);
    installscalar("ZD_f_cluster", f_cluster, DONT_CARE);
    installscalar("ZD_Pk_smooth", Pk_smooth, MUST_DEFINE);
    installscalar("ZD_qPk_fix_to_mean", qPk_fix_to_mean, DONT_CARE);
    installscalar("ZD_Pk_filename", Pk_filename, DONT_CARE);
    installscalar("ZD_Pk_powerlaw_index", Pk_powerlaw_index, DONT_CARE);
    installscalar("InitialConditionsDirectory", output_dir, MUST_DEFINE);
    installscalar("ZD_local_wisdom_dir", local_wisdom_dir, DONT_CARE);
    installscalar("ZD_density_filename", density_filename, DONT_CARE);
    installscalar("InitialRedshift", z_initial, MUST_DEFINE);
    installscalar("ZD_qonemode", qonemode, DONT_CARE);
    installvector("ZD_one_mode", one_mode, DONT_CARE);
    installscalar("ZD_qPLT", qPLT, DONT_CARE);
    installscalar("ZD_PLT_filename", PLT_filename, DONT_CARE);
    installscalar("ZD_qPLT_rescale", qPLTrescale, DONT_CARE);
    installscalar("ZD_PLT_target_z", PLT_target_z, DONT_CARE);
    installscalar("ZD_k_cutoff", k_cutoff, DONT_CARE);
    // zeldovich-MPI never applies ZD_f_NL or reads the ZD_f_NL_<shape> flags beyond logging them: they
    // record the f_NL (and shape) baked into the ZD_WhiteNoise noise. Legacy zeldovich-PLT applies
    // ZD_f_NL as local f_NL.
    installscalar("ZD_f_NL", f_NL, DONT_CARE);
    installscalar("ZD_f_NL_local", f_NL_local, DONT_CARE);
    installscalar("ZD_f_NL_equil", f_NL_equil, DONT_CARE);
    installscalar("ZD_f_NL_orthoCMB", f_NL_orthoCMB, DONT_CARE);
    installscalar("ZD_f_NL_orthoLSS", f_NL_orthoLSS, DONT_CARE);
    installscalar("ZD_n_s", n_s, DONT_CARE);
    installscalar("Omega_M", Omega_M, DONT_CARE);
    installscalar("ICFormat", ICFormat, MUST_DEFINE);
    installscalar("AllowDirectIO", AllowDirectIO, DONT_CARE);
    installscalar("ZD_Version", version, DONT_CARE);
    installscalar("ZD_CornerModes", CornerModes, DONT_CARE);
    // Optional external unit white noise, replacing the RNG draw (ZD_Seed is then unused):
    //   ZD_WhiteNoise       = absolute path stem; the files are <stem>_y.<y>, y = 0..N0/2
    //   ZD_WhiteNoiseLayout = "zfast" (index x*N0 + z, z fastest; monofonIC's output_k_space_slab files)
    //                         or "xfast" (index z*N0 + x, x fastest; the PNG noise generator, Ralf's files)
    // Each file is an N0 x N0 grid of (re, im) pairs, N0 >= N; float or double and N0 are inferred from
    // the file size, and N0 > N is cropped in k-space to the modes of the N^3 grid.
    installscalar("ZD_WhiteNoise", white_noise_stem, DONT_CARE);
    installscalar("ZD_WhiteNoiseLayout", white_noise_layout, DONT_CARE);
    // Removed 2026-11-23 (setup() stops with a pointer to the replacements):
    installscalar("ZD_WhiteNoiseDirectory", old_white_noise_dir, DONT_CARE);
    installscalar("ZD_white_noise_layout", old_white_noise_layout, DONT_CARE);
    installscalar("ZD_white_noise_name", old_white_noise_name, DONT_CARE);
}

int ZeldovichParameters::setup() {
    // Compute any derived quantities.  Look for errors.
    // Return 0 if all is well, 1 if this failed.

    if (version == -1) {
        fmt::print(stderr, R"(
*** ERROR: ZD_Version was not specified for zeldovich-PLT.  New ICs should
    specify ZD_Version = 2; legacy ICs (pre-November 2019) should use
    ZD_Version = 1 to reproduce the old phases.  Please specify one of
    these in the parameter file.
)");
        exit(1);
    }

    assert(version == 1 || version == 2);

    if (version == 1) {
        fmt::print(stderr, R"(
*** WARNING: zeldovich-PLT is being invoked with ZD_Version = 1.
    This means that the output phases depend on the ZD_NumBlock tuning parameter,
    so version 1 should only be used for backwards compatibility.  Use ZD_Version = 2
    for new ICs.

)");
    }

    ppd = (int64_t) round(cbrt(np));
    ZD_ERR("Generating ICs for ppd = {:d}\n", ppd);
    assert(ppd * ppd * ppd == np);
    assert(ppd <= MAX_PPD);

    if (version == 1) {
        // NumBlock is only used in version 1
        if (numblock <= 0) {
            fmt::print(stderr,
                       "*** ERROR: ZD_Version = 1 requires ZD_NumBlock "
                       "(legacy zeldovich-PLT slab tuning).\n");
            exit(1);
        }
        if (k_cutoff != 1.) {
            // Critical for random number synchronization among different ppd
            int numblock_old = numblock;
            numblock         = numblock * k_cutoff + .5;  // Ensure rounding
            fmt::print(
               stderr,
               "Note: using k_cutoff={:f} means that we are using NumBlock={:d} instead of the supplied value of NumBlock={:d}\n",
               k_cutoff,
               numblock,
               numblock_old
            );
        }
    }

    // Check for illegal values
    assert(!(boxsize <= 0.0));
    assert(!(ppd <= 0));
    assert(!(Pk_scale <= 0.0));
    assert(!(Pk_norm < 0.0));

    if (abacus_num_z_ranks < 1) {
        ZD_ERR("NumZRanks = {:d} must be >= 1\n", abacus_num_z_ranks);
        exit(1);
    }

    if ((bool) (Pk_sigma > 0) == (bool) (Pk_sigma_ratio > 0)) {
        ZD_ERR("Must specify exactly one of Pk_sigma or Pk_sigma_ratio!\n");
        exit(1);
    }

    assert(
       f_cluster > 0. && f_cluster <= 1.
    );  // Anything outside this range is probably a bug

    // Must specify exactly one of Pk file or power law index
    assert((!Pk_filename.empty()) != (bool) (Pk_powerlaw_index != 1000));
    if (Pk_powerlaw_index != 1000)
        assert(Pk_powerlaw_index <= 0);  // technically the code supports blue spectra,
                                         // but it's more likely input error!
    if (qPLT) assert(!PLT_filename.empty());
    assert(k_cutoff >= 1);

    // If using PLT, you probably want an output format with velocities
    if (qPLT) assert(ICFormat.rfind("RV", 0) == 0);

    // Compute derived quantities
    separation  = boxsize / ppd;  // Length per grid point
    nyquist     = M_PI / separation;
    fundamental = 2.0 * M_PI / boxsize;  // The k spacing

    if (qonemode)
        ZD_ERR("one_mode: {:d}, {:d}, {:d}\n", one_mode[0], one_mode[1], one_mode[2]);

    if (!old_white_noise_dir.empty() || !old_white_noise_layout.empty() || !old_white_noise_name.empty()) {
        ZD_ERR("ZD_WhiteNoiseDirectory, ZD_white_noise_layout and ZD_white_noise_name were removed on 2026-11-23.\n"
               "  Use ZD_WhiteNoise = \"<directory>/<file stem>\" (files <stem>_y.<y>, e.g. .../noise/output_k_space_slab\n"
               "  for monofonIC, .../phi_local_fNL10_divided for the PNG generator) and\n"
               "  ZD_WhiteNoiseLayout = \"zfast\" (was \"monofonic\") or \"xfast\".\n");
        exit(1);
    }
    if (!white_noise_stem.empty()) {
        if (white_noise_layout != "zfast" && white_noise_layout != "xfast") {
            ZD_ERR("ZD_WhiteNoiseLayout = \"{:s}\" must be \"zfast\" or \"xfast\" when ZD_WhiteNoise is set\n",
                   white_noise_layout);
            exit(1);
        }
        if (!white_noise_stem.is_absolute()) {
            ZD_ERR("ZD_WhiteNoise = {:s} must be an absolute path stem (files <stem>_y.<y>)\n",
                   white_noise_stem.string());
            exit(1);
        }
        const fs::path first = white_noise_stem.string() + "_y.0";
        if (!fs::exists(first)) {
            ZD_ERR("No white noise file {:s} (ZD_WhiteNoise is the path stem: <directory>/<stem>, files <stem>_y.<y>)\n",
                   first.string());
            exit(1);
        }
        ZD_ERR("Reading external white noise {:s}_y.<y> (layout {:s}); ZD_Seed is unused\n",
               white_noise_stem.string(), white_noise_layout);
    } else if (!white_noise_layout.empty()) {
        ZD_ERR("ZD_WhiteNoiseLayout is set but ZD_WhiteNoise is not\n");
        exit(1);
    }

    if (f_NL != 0.) {
        // Never applied: zeldovich-MPI does not add f_NL.
        ZD_ERR("ZD_f_NL = {:g} (the f_NL baked into the input white noise; not applied here)\n", f_NL);
    }

    return 0;
}

void ZeldovichParameters::print(FILE *fp) {
    // Print the results
    time_t t = time(0);
    tm *now  = localtime(&t);

    WriteHStream(fp, *inputstream);
    fmt::print(fp, "#modified by ");
    fmt::print(fp, VERSION);
    fmt::print(fp, " TIME:  ");
    fmt::print(fp, "{:s}", asctime(now));
    fmt::print(fp, "\n");
    fmt::print(fp, "\n");
    double *ainit;
    ainit  = new double;
    *ainit = 1.0 / (1 + z_initial);
    std::cout << *ainit << "\n";
    // fwrite(ainit,sizeof(double),1,fp);
    long long int *np;
    np  = new long long int;
    *np = ppd * ppd * ppd;
    // fwrite(np,sizeof(long long int),1,fp);

    return;
}
