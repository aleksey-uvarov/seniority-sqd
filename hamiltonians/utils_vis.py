import py3Dmol
import pyscf.tools

def save_molecular_orbitals(mol, mf, filename_base,list_save=[]):
    if len(list_save) == 0:
        for i in range(mol.nao):
            pyscf.tools.cubegen.orbital(mol, filename_base + f'_{i}.cube', mf.mo_coeff[:,i])
    else:
        for i in list_save:
            pyscf.tools.cubegen.orbital(mol, filename_base + f'_{i}.cube', mf.mo_coeff[:,i])
    
    return None

def save_molecular_orbitals_tz(mol, mo_coef, filename_base,list_save=[]):
    if len(list_save) == 0:
        for i in range(mol.nao):
            pyscf.tools.cubegen.orbital(mol, filename_base + f'_{i}.cube', mo_coef[:,i])
    else:
        for i in list_save:
            pyscf.tools.cubegen.orbital(mol, filename_base + f'_{i}.cube', mo_coef[:,i])

    return None

def start_vis(geo=None):
    view = py3Dmol.view()
    
    if geo is None:
        return view
    
    view.addModel(geo, 'xyz')
    return view

def stylize_view(view):
    view.addStyle({
        'stick'  : {'radius' : 0.05},
        'sphere' : {'scale' : 0.1}
    })


def draw_orbital(view, filename, isoval=0.04):
    with open(filename, 'r') as f:
        cube_data = f.read()

    view.addVolumetricData(
        cube_data,
        'cube',
        {
            'isoval'  : isoval, 
            'color'   : 'blue', 
            'opacity' : 0.75
        }
    )

    view.addVolumetricData(
        cube_data,
        'cube',
        {
            'isoval'  : -isoval,
            'color'   : 'red',
            'opacity' : 0.75
        }
    )

    return None
