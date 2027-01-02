# Sources

The reference is exact: a speed u(z) that varies as a sine with wave number k = 2 pi / wave length keeps its shape and decays as exp(-viscosity k² time). `decay.csv` is this formula with the time in units of 1 / (viscosity k²); `exact.csv` holds the zero error.

The stabiliser mixes the stress of the collision with the stress that follows from the differences of the speed between neighbour cells (hybrid recursive regularisation, after Jacob, Malaspinas and Sagaut; see the solver's own text). 1 means off. Its cost is not part of the exact solution; it is what is measured here.
