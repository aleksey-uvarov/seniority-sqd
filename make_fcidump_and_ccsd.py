import pyscf
import argparse
import pyscf.cc
from pyscf import tools, mcscf
import numpy as np

if __name__ =="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mol", help="Molecule geometry specified the way pyscf understands")
    parser.add_argument("spin", type=int)
    parser.add_argument("ncas", help="number of active orbitals", type=int)
    parser.add_argument("nelecas", help="number of active electrons", type=int)
    parser.add_argument("outname")
    # parser.add_argument("--ncore", help="number of frozen-core MOs", type=int, default=0)
    # parser.add_argument("--ncore", help="number of frozen-core MOs", type=int, default=0)
    # parser.add_argument("--nactive", help="Number of active orbitals", type=int, default=None)
    parser.add_argument("--basis", default="sto-6g")
    parser.add_argument("--run_casci", action="store_true")
    args = parser.parse_args()

    mol = pyscf.gto.Mole()
    mol.build(
        atom=args.mol,
        basis=args.basis,
        spin=args.spin
    )

    scf = pyscf.scf.RHF(mol).run()

    # if args.nactive is not None:
    #     frozen_mos = list(range(args.ncore)) + list(range(args.ncore + args.nactive, mol.nao))
    # else:
    #     frozen_mos = list(range(args.ncore))
    qty_frozen = mol.nelec[0] - args.nelecas // 2
    # lowest_virtual =
    frozen_mos = list(range(qty_frozen)) + list(range(args.ncas + qty_frozen, mol.nao))
    print(frozen_mos)
    ccsd = pyscf.cc.CCSD(scf, frozen=frozen_mos)
    ccsd.kernel()
    t1 = ccsd.t1
    t2 = ccsd.t2

    # ncas, nelecas = (2, 2)  # must be the number of active atomic orbitals and the number of active electrons

    mycas = mcscf.CASCI(scf, args.ncas, args.nelecas)
    if args.run_casci:
        mycas.kernel()
        print("CASCI energy", mycas.e_tot)
    pyscf.tools.fcidump.from_mcscf(mycas, args.outname + "_FCIDUMP")
    np.savetxt(args.outname + "_t1.txt", t1)
    np.save(args.outname + "_t2", t2)

    # mo_coeff = scf.mo_coeff[:, [6, 7]]
    # mo_occ = scf.mo_occ[[6, 7]]
    #
    # # Write FCIDUMP
    # # tools.fcidump.from_mo(mol, 'FCIDUMP', mo_coeff, mo_occ)
    #
    # tools.fcidump.from_scf(
    #     scf,
    #     'FCIDUMP',
    #     ncore=args.ncore,  # number of lowest orbitals frozen
    #     ncas=args.nactive,  # number of orbitals to KEEP as "active"
    # )

    # tools.fcidump.from_mo(scf, )
    #
    # tools.fcidump.from_scf(
    #     scf,
    #     'FCIDUMP',
    #     ncore=args.ncore,  # number of lowest orbitals frozen
    #     ncas=args.nactive,  # number of orbitals to KEEP as "active"
    # )
