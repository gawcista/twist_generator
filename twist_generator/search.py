from numpy import array,gcd
from twist_generator.tools import calc_angle,calc_cell_mismatch,require_lattice
from twist_generator.generator import generate_square_100,generate_square_110,generate_hexagonal_210,generate_rectangular_100,generate_aligned

def _emit(rows,row,fmt):
	rows.append(row)
	print(fmt%row)

# primitive_only: m,n both odd gives a doubled cell; the same angle appears in the other square family
def search_square_100(Mcut,lattice,writeflag=False,primitive_only=True):
	require_lattice(lattice,'square')
	rows = []
	for m in range(1,Mcut+1):
		for n in range(1,m):
			if gcd(m,n)!=1 or (primitive_only and m%2==1 and n%2==1):
				continue
			v1 = m*array(lattice.basis[0])+n*array(lattice.basis[1])
			v2 = m*array(lattice.basis[0])-n*array(lattice.basis[1])
			angle = calc_angle(v1,v2)
			natoms = 2*(m**2+n**2)*lattice.nions
			_emit(rows,(m,n,angle,natoms),"%d\t%d\t%.3f\t%d")
			if writeflag:
				generate_square_100(m,n,lattice,filename='%.3f_%d_m%d_n%d.vasp'%(angle,natoms,m,n))
	return rows

def search_square_110(Mcut,lattice,writeflag=False,primitive_only=True):
	require_lattice(lattice,'square')
	rows = []
	for m in range(1,Mcut+1):
		for n in range(1,m):
			if gcd(m,n)!=1 or (primitive_only and m%2==1 and n%2==1):
				continue
			v1 = m*array(lattice.basis[0])+n*array(lattice.basis[1])
			v2 = n*array(lattice.basis[0])+m*array(lattice.basis[1])
			angle = calc_angle(v1,v2)
			natoms = 2*(m**2+n**2)*lattice.nions
			_emit(rows,(m,n,angle,natoms),"%d\t%d\t%.3f\t%d")
			if writeflag:
				generate_square_110(m,n,lattice,filename='%.3f_%d_m%d_n%d.vasp'%(angle,natoms,m,n))
	return rows

def search_hexagonal_210(Mcut,lattice,writeflag=False):
	require_lattice(lattice,'hexagonal')
	rows = []
	for m in range(1,Mcut+1):
		for n in range(-(m-1),2*m):
			if gcd(m,n)==1 and m!=2*n:
				v1 = m*array(lattice.basis[0])+n*array(lattice.basis[1])
				v2 = m*array(lattice.basis[0])-(n-m)*array(lattice.basis[1])
				angle = calc_angle(v1,v2)
				natoms = 2*(m**2+n**2-m*n)*lattice.nions
				_emit(rows,(m,n,angle,natoms),"%d\t%d\t%.3f\t%d")
				if writeflag:
					generate_hexagonal_210(m,n,lattice,filename='%.3f_%d_m%d_n%d.vasp'%(angle,natoms,m,n))
	return rows

def search_rectangular_100(Mcut,lattice,*,strain_tol=0.01,Qcut=None,writeflag=False):
	require_lattice(lattice,'rectangular')
	a,b = lattice.cell_length()[:2]
	basis = array(lattice.basis,dtype=float)
	Qcut = 4*Mcut if Qcut is None else Qcut
	rows = []
	for m in range(1,Mcut+1):
		for n in range(1,Mcut+1): # n may exceed m: a and b are not equivalent
			if gcd(m,n)!=1:
				continue
			for q in range(1,Qcut+1): # smallest q within tolerance gives the smallest cell
				p = int(round(q*n*b**2/(m*a**2))) # a1' perpendicular to b1' when p/q = n b^2/(m a^2)
				if p<1 or gcd(p,q)!=1:
					continue
				P1 = array([[m,-p,0],[n,q,0],[0,0,1]])
				P2 = array([[m,p,0],[-n,q,0],[0,0,1]])
				angle,strains = calc_cell_mismatch(P1.T @ basis,P2.T @ basis)
				strain = max(strains,key=abs)
				if abs(strain)<strain_tol:
					angle = abs(angle)
					natoms = 2*(m*q+n*p)*lattice.nions
					rows.append((m,n,p,q,angle,natoms,strain))
					print("%d\t%d\t%d\t%d\t%.3f\t%d\t%.3f%%"%(m,n,p,q,angle,natoms,100*strain))
					if writeflag:
						generate_rectangular_100(m,n,p,q,lattice,filename='%.3f_%d_m%d_n%d_p%d_q%d.vasp'%(angle,natoms,m,n,p,q))
					break
	return rows

def search_aligned(Mcut,latticeA,latticeB,strain_tol=0.001,writeflag=False):
	rows = []
	a = latticeA.cell_length()[0]
	b = latticeB.cell_length()[0]
	for m in range(1,Mcut+1):
		a_new = m*a
		n = round(a_new/b)
		b_new = n*b
		eta = (b_new-a_new)/a_new
		if abs(eta)<strain_tol:
			rows.append((m,n,a_new,eta))
			print("%d\t%d\t%.3f\t%.3f%%"%(m,n,a_new,eta*100))
			if writeflag:
				generate_aligned(latticeA,latticeB,m,n,d=4,filename="%d_%d.vasp"%(m,n))
	return rows
