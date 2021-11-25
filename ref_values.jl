using PWDFT

xc = "VWN"
etol = 1e-6
a = 16.0
ecut = 16.0

H = Atoms(xyz_string="""
               1

               H  0.0  0.0  0.0""", LatVecs=gen_lattice_sc(a) )

He = Atoms(xyz_string="""
               1

               He  0.0  0.0  0.0""", LatVecs=gen_lattice_sc(a) )

H2 = Atoms(xyz_string="""
               2

               H  0.0  0.0  0.0
               H  1.4  0.0  0.0
               """,  in_bohr=true,LatVecs=gen_lattice_sc(a) )

systems = (H,He,H2)

for atoms in systems
    Ham = Hamiltonian( atoms, ecut, xcfunc=xc, use_xc_internal=false)
    println(Ham)
    KS_solve_Emin_PCG!( Ham, etot_conv_thr=etol)
    E_elec = Ham.energies.Kinetic + Ham.energies.Ps_loc + Ham.energies.Ps_nloc + Ham.energies.Hartree + Ham.energies.XC + Ham.energies.mTS
end
