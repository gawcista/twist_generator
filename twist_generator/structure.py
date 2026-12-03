from twist_generator.tools import calc_angle,get_symmetry_info,print_symmetry_info
from numpy import linalg,floor,ceil,array,where
from copy import deepcopy

class atom_unit:
	element=''
	dynamics=''
	position = []

	def __init__(self,position=None,element='',dynamics=None):
		self.position = [] if position is None else position
		self.element = element
		self.dynamics = ['T','T','T'] if dynamics is None else dynamics

	def read_poslines(self,pos_line):
		# read data from a position line (string): 
		# "r_a r_b r_c d_a d_b d_c" 
		# r_i is the fractional position on i-axis; 
		# d_i is a boolean value decides the states of selective dynamics
		pos_list = pos_line.split()
		self.position = [float(pos_list[0]),float(pos_list[1]),float(pos_list[2])]
		if len(pos_list) >= 6:
			self.dynamics = [pos_list[3],pos_list[4],pos_list[5]]

	def set_position(self,position):
		self.position = position

	def set_position_c(self,c):
		self.position[2] = c

	def set_element(self,element):
		self.element = element

	def set_dynamics(self,dynamics):
		self.dynamics = dynamics

	def to_Cartesian(self,basis):
		# convert fractional position to Cartesian position
		cartesian = (array(basis).T.dot(array(self.position))).tolist()
		return cartesian

class atomic_structure:
	title = ''
	frac = 1.0
	basis = []
	elements = []
	natoms = []
	selective_dynamics = 1
	tag = 'Direct'
	atom = []
	nions = 0
	thickness = 0

	def __init__(self,file='POSCAR',mode='vasp',title=None,symcheck=False,symprec=1e-5,angle_tolerance=-1.0,*args, **kwargs):
		self.title = ''
		self.frac = 1.0
		self.basis = []
		self.elements = []
		self.natoms = []
		self.selective_dynamics = 1
		self.tag = 'Direct'
		self.atom = []
		self.nions = 0
		self.thickness = 0
		if mode == 'vasp':
			self.generate_from_vasp(file,*args, **kwargs)
		if mode == 'lammps':
			self.generate_from_lammps(file,*args, **kwargs)
		if mode == 'empty':
			pass

		if title is not None:
			self.title = title
		if mode!='empty' and symcheck:
			self.print_symmetry(label='Input symmetry',symprec=symprec,angle_tolerance=angle_tolerance)

	def generate_from_vasp(self,file='POSCAR',auto_standardize=False):
		# initialize a lattice from a POSCAR file
		with open(file,'r') as fin:
			POSCAR_lines = fin.readlines()
		self.title = POSCAR_lines[0].strip()
		self.frac = float(POSCAR_lines[1].split()[0])
		self.basis = []
		for i in range(3):
			x = float(POSCAR_lines[i+2].split()[0])
			y = float(POSCAR_lines[i+2].split()[1])
			z = float(POSCAR_lines[i+2].split()[2])
			self.basis.append([x,y,z])
		self.elements = POSCAR_lines[5].split()
		if not self.elements or self.elements[0].lstrip('+-').isdigit():
			raise ValueError("POSCAR must contain an element symbol line (VASP5 format).")
		self.natoms = []
		for s in POSCAR_lines[6].split():
			self.natoms.append(int(s))
		if POSCAR_lines[7].split()[0][0] in ['S','s']:
			self.selective_dynamics = 1
		else:
			self.selective_dynamics = 0
		# VASP rule: C/c/K/k means Cartesian, anything else Direct
		if POSCAR_lines[7+self.selective_dynamics].split()[0][0] in ['C','c','K','k']:
			self.tag = 'Cartesian'
		else:
			self.tag = 'Direct'
		self.nions = 0
		self.atom = []
		for i in range(len(self.elements)):
			for j in range(self.natoms[i]):
				self.nions += 1
				atom_ij = atom_unit(element=self.elements[i])
				atom_ij.read_poslines(POSCAR_lines[8+self.selective_dynamics+self.nions-1])
				self.atom.append(atom_ij)
		self.normalize()
		if auto_standardize:
			self.standardize()

	def generate_from_lammps(self,file='POSCAR',mass_dict=None,auto_standardize=False):
		if mass_dict is None:
			mass_dict = {10.811:'B',14.0067:'N',12.0107:'C'}
		with open(file,'r') as fin:
			lines_raw = fin.readlines()
			lines = [line.strip() for line in lines_raw if line.strip()]
		self.title = lines[0]
		self.frac = 1.0
		self.nions = int(lines[1].split()[0])
		self.tag = 'Cartesian'
		ntypes = int(lines[2].split()[0])
		xx = float(lines[3].split()[1])-float(lines[3].split()[0])
		yy = float(lines[4].split()[1])-float(lines[4].split()[0])
		zz = float(lines[5].split()[1])-float(lines[5].split()[0])
		xy = float(lines[6].split()[0])
		xz = float(lines[6].split()[1])
		yz = float(lines[6].split()[2])
		self.set_basis([[xx,0.,0.],[xy,yy,0.],[xz,yz,zz]])
		element_dict={}
		atom_element=[]
		for i in range(ntypes):
			index_element = int(lines[8+i].split()[0])
			mass_element = float(lines[8+i].split()[1])
			element_dict[index_element] = mass_dict[mass_element]
			if mass_dict[mass_element] not in self.elements:
				self.elements.append(mass_dict[mass_element])
				self.natoms.append(0)
				atom_element.append([])
		line_start = 9 + ntypes
		for i in range(self.nions):
			element  = element_dict[int(lines[line_start+i].split()[2])]
			x = float(lines[line_start+i].split()[4])
			y = float(lines[line_start+i].split()[5])
			z = float(lines[line_start+i].split()[6])
			atom_i = atom_unit([x,y,z],element)
			self.natoms[self.elements.index(element)] += 1
			
			atom_element[self.elements.index(element)].append(atom_i)
		self.atom = sum(atom_element,[])
		self.normalize()
		if auto_standardize:
			self.standardize()

	def normalize(self):
		# fold the scale factor into basis and store Direct coordinates
		basis = array(self.basis,dtype=float)
		if self.frac<0:
			# negative scale factor is the target cell volume
			scale = (-self.frac/abs(linalg.det(basis)))**(1.0/3.0)
		else:
			scale = self.frac
		self.basis = (basis*scale).tolist()
		if self.tag=='Cartesian':
			for atom in self.atom:
				atom.position = (array(atom.position,dtype=float)*scale).tolist()
		self.frac = 1.0
		self.cart2direct()

	def reset(self):
		self.frac = 1.0
		self.basis = []
		self.elements = []
		self.natoms = []
		self.selective_dynamics = 1
		self.tag = 'Direct'
		self.atom = []
		self.nions = 0

	def set_basis(self,basis,ab_only=False):
		if ab_only:
			self.basis[0]= basis[0]
			self.basis[1]= basis[1]
		else:
			self.basis=basis

	def add_atom(self,atom):
		if atom.element not in self.elements:
			self.elements.append(atom.element)
			self.natoms.append(0)
		i = self.elements.index(atom.element)
		pos = 0
		for j in range(i+1):
			pos += self.natoms[j]
		self.nions += 1
		self.natoms[i] += 1
		self.atom.insert(pos,atom)

	def del_atom(self,i):
		self.nions -= 1
		index = self.elements.index(self.atom[i].element)
		self.natoms[index] -= 1
		del(self.atom[i])

	def cell_angle(self):
		alpha = round(calc_angle(self.basis[0],self.basis[2]),6)
		beta = round(calc_angle(self.basis[1],self.basis[2]),6)
		gamma = round(calc_angle(self.basis[0],self.basis[1]),6)
		return [alpha,beta,gamma]

	def cell_length(self):
		a = linalg.norm(self.basis[0])
		b = linalg.norm(self.basis[1])
		c = linalg.norm(self.basis[2])
		return [a,b,c]

	def get_symmetry(self,symprec=1e-5,angle_tolerance=-1.0):
		return get_symmetry_info(self,symprec=symprec,angle_tolerance=angle_tolerance)

	def print_symmetry(self,label='Symmetry',symprec=1e-5,angle_tolerance=-1.0):
		return print_symmetry_info(self,label=label,symprec=symprec,angle_tolerance=angle_tolerance)

	def strain(self,strain_list):
		for i in range(3):
			self.basis[i]=(array(self.basis[i])*strain_list[i]).tolist()
	
	def add_vaccum(self,d=None,type='add'):
		old_c = self.basis[-1][-1]
		if type == 'add':
			new_c = old_c + d
		elif type == 'set':
			new_c = d
		if self.tag=='Direct':
			for i in range(self.nions):
				self.atom[i].set_position_c(self.atom[i].position[-1]*old_c/new_c)
		self.basis[-1][-1]=new_c
		self.standardize()

	def cart2direct(self):
		if self.tag !='Direct':
			self.tag = 'Direct'
			basis_inv = linalg.inv(array(self.basis).T)
			for atom in self.atom:
				atom.position=(basis_inv @ array(atom.position,dtype=float)).tolist()
	
	def direct2cart(self):
		if self.tag !='Cartesian':
			self.tag = 'Cartesian'
			for atom in self.atom:
				atom.position=(array(self.basis).T @ array(atom.position,dtype=float)).tolist()


	def standardize(self):
		def vec_shift(v):
			v_new = v[:]
			for i in range(3):
				flag=True
				while flag:
					if v_new[i]<-0.5:
						v_new[i] += 1
						flag=True
					elif v_new[i]>=0.5:
						v_new[i] -= 1
						flag=True
					else:
						flag=False
			return v_new
		if self.tag == 'Cartesian':
			self.cart2direct()
		c_min = 1
		c_max = -1
		for atom in self.atom:
			atom.position = vec_shift(atom.position)   

			if atom.position[-1]>c_max:
				c_max=atom.position[2]
			if atom.position[-1]<c_min:
				c_min=atom.position[2]
		if c_max-c_min>0.5:
			self.thickness = 1-(c_max-c_min) 
		else:
			self.thickness = c_max-c_min
		center = c_min+self.thickness/2
		for atom in self.atom:
			atom.set_position_c((atom.position[2]+0.5-center)%1)

	def checkcenter(self):
		if self.tag == 'Cartesian':
			self.cart2direct()
		c_min = 1
		c_max = -1
		for atom in self.atom:   
			if atom.position[-1]>c_max:
				c_max=deepcopy(atom.position[2])
			if atom.position[-1]<c_min:
				c_min=deepcopy(atom.position[2])
		if c_max-c_min>0.5:
			thickness = 1-(c_max-c_min) 
		else:
			thickness = c_max-c_min
		center = c_min+thickness/2
		print(c_min,c_max,center,thickness)

	def transform(self,P=[[1,0,0],[0,1,0],[0,0,1]],p=[0,0,0]):
		P = array(P,dtype=float)
		det = linalg.det(P)
		if abs(det)<1e-8:
			raise ValueError("The determinant of the transformation matrix is 0.")
		if det<0:
			print("-Warning: The transform matrix changes the coordinate system from right- to left-handed.")
		if abs(det-1)>1e-8:
			print("-The transform matrix changes the cell volume.")
		source = deepcopy(self)
		source.cart2direct()
		latticeNew = deepcopy(source)
		latticeNew.reset()
		latticeNew.frac = self.frac
		latticeNew.set_basis((array(source.basis).T.dot(P)).T.tolist())
		inv_P = linalg.inv(P)
		# enumerate old-cell translations covering the new cell's bounding box
		corners = array([[i,j,k] for i in (0,1) for j in (0,1) for k in (0,1)],dtype=float) @ P.T
		lo = floor(corners.min(axis=0)).astype(int)-1
		hi = ceil(corners.max(axis=0)).astype(int)+1
		shifts = array([[i,j,k] for i in range(lo[0],hi[0]+1)
								for j in range(lo[1],hi[1]+1)
								for k in range(lo[2],hi[2]+1)],dtype=float)
		tol = 1e-4
		for atom in source.atom:
			new_pos = (array(atom.position,dtype=float)%1.0+shifts) @ inv_P.T
			nearest = new_pos.round()
			new_pos = where(abs(new_pos-nearest)<tol,nearest,new_pos) # snap to cell faces
			inside = ((new_pos>=0)&(new_pos<1)).all(axis=1)
			for position in new_pos[inside]:
				latticeNew.add_atom(atom_unit(((position+array(p))%1.0).tolist(),atom.element,atom.dynamics[:]))
		if (abs(P-P.round())<1e-8).all():
			expected = int(round(abs(det)))*self.nions
			if latticeNew.nions!=expected:
				raise ValueError("transform produced %d atoms, expected %d."%(latticeNew.nions,expected))
		latticeNew.standardize()
		return latticeNew

	def print_POSCAR(self,file='CONTCAR',symcheck=False,symprec=1e-5,angle_tolerance=-1.0):
		with open(file,'wt') as fout:
			print(self.title,file=fout)
			print("%19.14f"%(self.frac),file=fout)
			for i in range(3):
				print(" %22.16f %22.16f %22.16f"%(self.basis[i][0],self.basis[i][1],self.basis[i][2]),file=fout)
			for val in self.elements:
				print("   %-2s"%(val),end='',file=fout)
			print(file=fout)
			for val in self.natoms:
				print("   %-2d"%(val),end='',file=fout)  #vasp POSCAR standard "%6d"
			print(file=fout)
			if self.selective_dynamics == 1:
				print('Selective Dynamics',file=fout)
			print(self.tag,file=fout)
			for i in range(self.nions):
				print(" %20.16f %20.16f %20.16f"%(self.atom[i].position[0],self.atom[i].position[1],self.atom[i].position[2]),end='',file=fout)
				if self.selective_dynamics == 1:
					print(" %s %s %s"%(self.atom[i].dynamics[0],self.atom[i].dynamics[1],self.atom[i].dynamics[2]),file=fout)
				else:
					print(file=fout)
		if symcheck:
			self.print_symmetry(label='Output symmetry',symprec=symprec,angle_tolerance=angle_tolerance)
