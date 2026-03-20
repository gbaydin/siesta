After the extension of the STM code to non-collinear systems the
compatibility with the [WsXM utility](https://www.wsxm.eu/) was
lost for spin-polarized and non-collinear (and SOC) calculations.

To keep the compatibility of LDOS files with WsXM the first "spin
block" should be the charge, as it is for non-spin-polarized
calculations.  There are also issues of extra information in the first
records.  A first solution is to write a simple converter from the new
LDOS file format to the legacy one. This is implemented in the `ldos_to_legacy`
program in this directory, which processes only the charge density in the
LDOS file.

This can be extended to write spin components instead of the charge,
and even, as in `plstm`, projections of spin on the tip moment if the
latter is polarized.  Actually, this file-conversion functionality
could be put in `plstm` itself.