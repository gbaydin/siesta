#
# Simple awk script to create a "digest" of key results in a
# SIESTA .out file.
# This digest can then be compared with a reference to help in
# finding discrepancies.
# The tolerances (widths of decimal fields) in this version are
# hard-wired.
#
# A. Garcia, Feb. 2011
#
# basic params
#
BEGIN{
    print "%YAML 1.2"; print "---";
    print ""; print "siesta:"
}
/k-grid: Cutoff / {printf "  %-20s %20.6f\n", "kgrid-cutoff:", $6}
# New outputs use a different string for this. Note that they may also contain
# a prefix, so the number of columns in these lines varies, and we need to
# identify the numerical value by counting columns starting from the last one.
/k-cutoff \(effective\)/ {printf "  %-20s %20.6f\n", "kgrid-cutoff:", $(NF-1)}
#
# basic geometry
#
/Cell vector modules / {printf "  %-20s [%10.6f,%10.6f,%10.6f]\n", "Cellvec:", $7, $8, $9}
/Cell angles /     {printf "  %-20s [%10.4f,%10.4f,%10.4f]\n", "Cellang:", $6, $7, $8}
#
# energy components
#
/siesta: Ebs / {Ebs = $4} # {printf "  %-20s %20.6f\n", "Ebs:", $4}
/siesta: Eions / {Eions = $4}  #  {printf "  %-20s %20.6f\n", "Eions:", $4}
/siesta: Ena   / {Ena = $4} #{printf "  %-20s %20.6f\n", "Ena:", $4}
/siesta: Ekin  / {Ekin = $4} # {printf "  %-20s %20.6f\n", "Ekin:", $4}
/siesta: Edftu / {Edftu = $4} # {printf "  %-20s %20.6f\n", "Edftu:", $4}
/siesta: Eso   / {Eso = $4} #{printf "  %-20s %20.6f\n", "Eso:", $4}
/siesta: Enl   / {Enl = $4} #{printf "  %-20s %20.6f\n", "Enl:", $4}
/siesta: Eharris / {Eharris = $4} #  {printf   "  %-20s %20.6f\n", "Eharris:", $4}
/siesta: Etot / {Etot = $4} # {printf "  %-20s %20.6f\n", "Etot:", $4}
/siesta: FreeEng / {FreeEng = $4} #{printf "  %-20s %20.6f\n", "FreeEng:", $4}
/siesta: E_KS\(eV\)/ {KS_E = $4} # {printf "  %-20s %20.6f\n", "KS E:", $4}
/siesta: Eharris\(eV\)/ {Harris_E = $4 } # {printf "  %-20s %20.6f\n", "Harris E:", $4}
#
#forces
#
/sqrt\( Sum f/ {Res_force = $2} #{printf "  %-20s %20.6f\n", "Res force:", $2}
/constrained/ {Max_force = $2} # {printf "  %-20s %20.6f\n", "Max force:", $2}
#
#pressure
#
/Stress-tensor-Voigt/ {printf "  %-20s [%10.2f,%10.2f,%10.2f,%10.2f,%10.2f,%10.2f]\n", "Stress:", $3, $4, $5, $6, $7, $8}
#
# polarization
#
/Along the lattice vectors / {printf "  %-20s [%20.6f,%20.6f,%20.6f]\n", "Pol-latt:", $6, $7, $8}
/Along cartesian / {printf "  %-20s [%20.6f,%20.6f,%20.6f]\n", "Pol-cart:", $5, $6, $7}
#
# optical
#
/Checking f-sum rule/ {optical=1; f_sum_rule = $5} # {printf "  %-20s %20.6f\n", "f-sum rule:", $5}
#
# spin
#
/\(Qup-Qdown\)/ {spin=1; Spin_pol = $7} #{printf "  %-20s %20.6f\n", "Spin-pol:", $7}
#
# mulliken
#
/mulliken: Qtot / {mulliken=1; Qtot = $4} #{printf "  %-20s %20.6f\n", "Qtot:", $4}

END{
    print "energies:"
    printf "  %-20s %20.6f\n", "Ebs:", Ebs
    printf "  %-20s %20.6f\n", "Eions:", Eions
    printf "  %-20s %20.6f\n", "Ena:", Ena
    printf "  %-20s %20.6f\n", "Ekin:", Ekin
    printf "  %-20s %20.6f\n", "Edftu:", Edftu
    printf "  %-20s %20.6f\n", "Eso:", Eso
    printf "  %-20s %20.6f\n", "Enl:", Enl
    printf "  %-20s %20.6f\n", "Eharris:", Eharris
    printf "  %-20s %20.6f\n", "Etot:", Etot
    printf "  %-20s %20.6f\n", "FreeEng:", FreeEng
    printf "  %-20s %20.6f\n", "KS_E:", KS_E
    printf "  %-20s %20.6f\n", "Harris_E:", Harris_E
    printf "  %-20s %20.6f\n", "Etot:", Etot
    print "forces:"
    printf "  %-20s %20.6f\n", "Res_force:", Res_force
    printf "  %-20s %20.6f\n", "Max-force:", Max_force
    if (spin)  print "spin:"
    if (spin) printf "  %-20s %20.6f\n", "Spin_pol:", Spin_pol
    if (mulliken) print "mulliken:"
    if (mulliken) printf "  %-20s %20.6f\n", "Qtot:", Qtot
    if (optical) print "optical:"
    if (optical) printf "  %-20s %20.6f\n", "f_sum_rule:", f_sum_rule
    

}
