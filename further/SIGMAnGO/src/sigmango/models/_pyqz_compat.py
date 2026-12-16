"""Python 3 transformations from the frozen MAUVE pyqz 0.8.4.0 adapter.

The patched source must match the P0 runtime byte for byte. Keep the contour
calculation, eager map and integer division together with the syntax fixes.
"""

import re


def _replace_exact(
    source: str,
    old: str,
    new: str,
    label: str,
    *,
    expected: int = 1,
) -> str:
    count = source.count(old)
    if count != expected:
        raise RuntimeError(
            f"pyqz runtime patch {label!r} expected {expected} source matches, "
            f"but found {count}."
        )
    return source.replace(old, new)


def _replace_regex(
    source: str,
    pattern: str,
    replacement: str,
    label: str,
    *,
    expected: int,
) -> str:
    updated, count = re.subn(pattern, replacement, source, flags=re.MULTILINE)
    if count != expected:
        raise RuntimeError(
            f"pyqz runtime patch {label!r} expected {expected} source matches, "
            f"but found {count}."
        )
    return updated


def _aliases(source, **counts):
    for name, expected in counts.items():
        replacement = "np.inf" if name == "infty" else name
        source = _replace_regex(source, rf"np\.{name}\b", replacement, name, expected=expected)
    return source


def _patch_init(source: str) -> str:
    source = _replace_exact(
        source,
        "from pyqz import * # So that users only need to do import pyqz\n",
        "from .pyqz import * # Runtime Python-3 overlay\n",
        "package relative import",
    )
    source = _replace_exact(
        source,
        "from pyqz_metadata import __version__\n",
        "from .pyqz_metadata import __version__\n",
        "metadata relative import",
    )
    return source


def _patch_tools(source: str) -> str:
    source = _replace_exact(
        source,
        "import pyqz_metadata as pyqzm\nfrom pyqz_metadata import __version__\n",
        "from . import pyqz_metadata as pyqzm\n"
        "from .pyqz_metadata import __version__\n",
        "tools relative imports",
    )
    source = _aliases(source, int=4, float=2, str=12)
    source = _replace_exact(
        source,
        "    print ' '\n"
        "    print '  Success: %s resampled by a factor %ix%i and saved as %s' % \\\n"
        "           (fn.split('/')[-1],sampling,sampling,out_fn.split('/')[-1])\n",
        "    print(' ')\n"
        "    print('  Success: %s resampled by a factor %ix%i and saved as %s' %\n"
        "           (fn.split('/')[-1],sampling,sampling,out_fn.split('/')[-1]))\n",
        "tools success prints",
    )
    source = _replace_exact(
        source,
        "                print ' '\n"
        "                print str(counter)+'/'+str(loop_size)+': Running '+fn_out\n"
        "                print ' '\n",
        "                print(' ')\n"
        "                print(str(counter)+'/'+str(loop_size)+': Running '+fn_out)\n"
        "                print(' ')\n",
        "tools progress prints",
    )
    return source


def _patch_core(source: str) -> str:
    source = _replace_exact(
        source,
        "import matplotlib._cntr as cntr # To construct the KDE contours with plotting anything\n",
        "import contourpy\n",
        "contour backend import",
    )
    source = _replace_exact(
        source,
        "import pyqz_metadata as pyqzm\n"
        "from pyqz_metadata import __version__\n"
        "import pyqz_tools as pyqzt\n",
        "from . import pyqz_metadata as pyqzm\n"
        "from .pyqz_metadata import __version__\n"
        "from . import pyqz_tools as pyqzt\n",
        "core relative imports",
    )
    source = _aliases(source, int=4, float=1, str=3, infty=2)
    source = _replace_exact(
        source,
        "def get_global_qz_singlespec((j, final_cols, data, data_cols, which_grids,\n"
        "                              ids, qzs, Pk, kappa, struct, sampling, error_pdf, \n"
        "                              srs, flag_level, KDE_method, KDE_qz_sampling,\n"
        "                              KDE_do_singles, KDE_pickle_loc, verbose)):\n",
        "def get_global_qz_singlespec(args):\n"
        "    (j, final_cols, data, data_cols, which_grids,\n"
        "     ids, qzs, Pk, kappa, struct, sampling, error_pdf,\n"
        "     srs, flag_level, KDE_method, KDE_qz_sampling,\n"
        "     KDE_do_singles, KDE_pickle_loc, verbose) = args\n",
        "tuple parameter unpacking",
    )
    source = _replace_exact(
        source,
        "    nlines = len(data_cols)/2\n",
        "    nlines = len(data_cols)//2\n",
        "integer line count",
    )
    source = _replace_exact(
        source,
        "            results = map(get_global_qz_singlespec, jobs)    \n",
        "            results = list(map(get_global_qz_singlespec, jobs))\n",
        "eager map results",
    )
    source = _replace_exact(
        source,
        "            xv,yv = np.meshgrid(QZs_grid[qzs[0]],QZs_grid[qzs[1]])\n"
        "            # Now the magic function\n"
        "            c = cntr.Cntr(xv,yv, gridZ) \n"
        "            \n"
        "            paths = c.trace(pyqzm.PDF_cont_level) \n"
        "            npaths = len(paths)/2\n"
        "            paths = [Path(path,codes=paths[npaths+p]) for \n"
        "                       (p,path) in enumerate(paths[:npaths])] # Only keep the path nodes.\n",
        "            contour_generator = contourpy.contour_generator(\n"
        "                x=QZs_grid[qzs[0]], y=QZs_grid[qzs[1]], z=gridZ, name='serial'\n"
        "            )\n"
        "            paths = [Path(vertices) for vertices in\n"
        "                     contour_generator.lines(pyqzm.PDF_cont_level)]\n"
        "            npaths = len(paths)\n",
        "contour extraction",
    )
    source = _replace_exact(
        source,
        "        check1 = np.abs(mean_qz-mean_vert[qzs.index(qz)])/\\\n"
        "                                std_qz<=flag_level\n"
        "        check2 = np.abs(mean_qz-mean_vert[qzs.index(qz)])/\\\n"
        "                                err_vert[qzs.index(qz)]<=flag_level\n",
        "        with np.errstate(divide='ignore', invalid='ignore'):\n"
        "            check1 = np.abs(mean_qz-mean_vert[qzs.index(qz)])/\\\n"
        "                                    std_qz<=flag_level\n"
        "            check2 = np.abs(mean_qz-mean_vert[qzs.index(qz)])/\\\n"
        "                                    err_vert[qzs.index(qz)]<=flag_level\n",
        "zero-dispersion warning guard",
    )
    source = _replace_regex(
        source,
        r"^        print ' '$",
        "        print(' ')",
        "blank prints",
        expected=2,
    )
    print_replacements = {
        "            print '--> Received '+str(npoints)+' spectra ...'\n":
            "            print('--> Received '+str(npoints)+' spectra ...')\n",
        "            print '--> Received 1 spectrum ...'\n":
            "            print('--> Received 1 spectrum ...')\n",
        "                print '--> Dealing with them one at a time ... be patient now !'\n":
            "                print('--> Dealing with them one at a time ... be patient now !')\n",
        "                print '    (no status update until I am done ...)' \n":
            "                print('    (no status update until I am done ...)')\n",
        "                print '--> Launching the multiple processes ... ' \n":
            "                print('--> Launching the multiple processes ... ')\n",
        "        print 'All done in',dt.now()-starttime\n":
            "        print('All done in', dt.now()-starttime)\n",
    }
    for index, (old, new) in enumerate(print_replacements.items(), start=1):
        source = _replace_exact(source, old, new, f"core print {index}")
    return source


def patch(filename: str, source: str) -> str:
    transforms = {"__init__.py": _patch_init, "pyqz_tools.py": _patch_tools, "pyqz.py": _patch_core}
    if filename in transforms:
        return transforms[filename](source)
    return source
