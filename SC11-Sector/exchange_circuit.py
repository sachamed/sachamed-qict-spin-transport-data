"""OpenQASM 2 decomposition of the nearest-neighbour partial swap (from SC7)."""
def circuit(bits,angle,depth):
 lines=['OPENQASM 2.0;','include "qelib1.inc";','qreg q[8];','creg c[8];']
 def add(g,*qs):lines.append(g+' '+','.join(f'q[{i}]' for i in qs)+';')
 def zz(i,j):add('cx',i,j);add(f'rz({angle:.17g})',j);add('cx',i,j)
 for i,b in enumerate(bits):
  if b=='1':add('x',i)
 add('barrier',*range(8))
 for k in range(depth):
  for i in range(k%2,7,2):
   j=i+1;add('h',i);add('h',j);zz(i,j);add('h',i);add('h',j)
   add('sdg',i);add('sdg',j);add('h',i);add('h',j);zz(i,j);add('h',i);add('h',j);add('s',i);add('s',j)
   zz(i,j)
  add('barrier',*range(8))
 lines+= [f'measure q[{i}] -> c[{i}];' for i in range(8)]
 return '\n'.join(lines)+'\n'

