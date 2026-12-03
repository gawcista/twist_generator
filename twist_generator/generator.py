from twist_generator.build import build_bilayer,build_bilayer_aligned
from twist_generator.tools import require_lattice

def generate_bilayer(P1,P2,lattice,d=4,filename='CONTCAR',vacuum=None,symcheck=False,symprec=1e-5,angle_tolerance=-1.0,**kargs):
    bilayer=build_bilayer(P1,P2,d,lattice,vacuum=vacuum,**kargs)
    bilayer.print_POSCAR(filename,symcheck=symcheck,symprec=symprec,angle_tolerance=angle_tolerance)
    return bilayer

def generate_square_100(m,n,lattice,**kargs):
    require_lattice(lattice,'square')
    P1=[[m,-n,0],[n,m,0],[0,0,1]]
    P2=[[m,n,0],[-n,m,0],[0,0,1]]
    return generate_bilayer(P1,P2,lattice,**kargs)

def generate_square_110(m,n,lattice,**kargs):
    require_lattice(lattice,'square')
    P1=[[m,-n,0],[n,m,0],[0,0,1]]
    P2=[[n,-m,0],[m,n,0],[0,0,1]]
    return generate_bilayer(P1,P2,lattice,**kargs)

def generate_hexagonal_210(m,n,lattice,**kargs):
    require_lattice(lattice,'hexagonal')
    P1=[[m,-n,0],[n,m-n,0],[0,0,1]]
    P2=[[m,n-m,0],[m-n,n,0],[0,0,1]]
    return generate_bilayer(P1,P2,lattice,**kargs)

def generate_rectangular_100(m,n,p,q,lattice,**kargs):
    require_lattice(lattice,'rectangular')
    # layers mirrored about [100]: a1'=m*a+n*b, b1'=-p*a+q*b; a2'=m*a-n*b, b2'=p*a+q*b
    P1=[[m,-p,0],[n,q,0],[0,0,1]]
    P2=[[m,p,0],[-n,q,0],[0,0,1]]
    return generate_bilayer(P1,P2,lattice,**kargs)

def generate_aligned(latticeA,latticeB,m,n,d=4,filename='CONTCAR',vacuum=None,symcheck=False,symprec=1e-5,angle_tolerance=-1.0,**kargs):
    P1=[[m,0,0],[0,m,0],[0,0,1]]
    P2=[[n,0,0],[0,n,0],[0,0,1]]
    bilayer=build_bilayer_aligned(P1,P2,d,latticeA,latticeB,vacuum=vacuum,**kargs)
    bilayer.print_POSCAR(filename,symcheck=symcheck,symprec=symprec,angle_tolerance=angle_tolerance)
    return bilayer
