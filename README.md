# SimpleDFT

A simple density-functional theory (DFT) code 

It is implemented following the Prof. Thomas Arias lectures 
and proposed DFT++ pragmas. 

The simple-dft is the minimalistic protopye for the eminus code,   
which was used in the Master thesis of Wanja Timm Schulze (wangenau@protonmail.com)    
to explain theory and development in a very compact way. 

| Simple-DFT | Description |
| ------ | ------ |
| Language | Python3 | 
| Installation | very simple | 
| Dependencies | minimalistic, NumPy and SciPy | 
| Basis set| Plane waves (PW) |
| DFT | restricted Kohn-Sham (RKS) |
| Scope | atoms, molecules in a box, Gamma-point solids | 


# Installation 
The simple-dft code only uses standard scientific   
Python packages, i.e., NumPy and SciPy.   
If you have not already installed them,    
please see the following way to install them.   

```bash 
pip3 install -r requirements.txt
```

# Examples 

You can run the examples, i.e.,    
H atom, He atom, and H2 molecule,    
with the following command.    

```bash 
python3 examples.py 
``` 

# Files 

| Files | Description |
| ------ | ------ |
| atoms.py | Atoms object, principal input | 
| operators.py | DFT++ operators | 
| exc.py | Exchange-correlation functional |
| ewald.py | Ewald energy |
| scf.py | Self-consistent field (SCF) | 
| utils.py | Additional functionality | 
| examples.py | Examples, i.e., H, He and H2 | 
