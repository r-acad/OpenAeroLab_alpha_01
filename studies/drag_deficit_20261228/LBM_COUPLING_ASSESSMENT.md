# Could one of our lattice-Boltzmann solvers be coupled to the RANS solver for the stall? (assessment, 28 December 2026, 14:45)

User, 28 Dec: "Is there any chance of coupling one of our lattice-boltzmann solvers to our RANS solver to improve stall and post-stall?" Nothing built or run; readings of our records and of the papers named.

**Answer: yes, as a research step with stop points, not as a quick cure.**

**Form.** RANS (2-D) keeps the nose, the thin attached layer, the far field and the circulation. A 3-D lattice-Boltzmann LES box (uniform cells, periodic span) takes the rear upper side and the near wake. RANS gives the box its inflow with made-up turbulence added; the box gives back its mean flow and turbulent stresses averaged over span and time; repeat until the lift stands still. The return path is needed: separation sets the circulation. Sections that stall from the nose (NACA 0012) are not covered by a rear box.

**Precedents.** Geurts and Meinke 2012: RANS and LES coupled both ways on a stalling section (HGR-01, 12 degrees, Re 0.65e6), a quarter of the LES's points (13.2 against 51.4 million, span 0.02 c), close to pure LES and the tunnel; one finite-volume solver for both. Xue, Yao, Davidson 2022: finite-volume RANS velocity plus made-up turbulence as inflow of a lattice-Boltzmann LES, one way, channel at friction Reynolds number 180. NASA Ames 2018, lattice-Boltzmann LES on the wall-mounted hump: 105 million points, span 0.2 c, "accurate wall-model crucial", interfaces between cell sizes "very sensitive"; early results. No published coupling of the two for a stalling section was found (three searches).

**Cost here, estimated** (RTX 3080, 116 million cell updates per second, measured on one level with 1.67 million cells; lattice speed 0.08; about 0.63 kB per cell, a CPU figure): box 1.2 x 0.35 c. Cells 0.0025 c, span 0.3 c: 8.1 million cells, about 5 GB, 5.8 minutes per chord time, 4.8 h for 50. Cells 0.002 c, span 0.2 c: 10.5 million, 6.6 GB, 7.9 h. That is a tenth of NASA's points, so resolution is a risk. Refined levels run about ten times slower on this card: one level only.

**What is missing.** (1) A wall treatment that works: the GPU solver's has unit defects and no measurable effect, never validated; the CPU octree solver's gives the channel at friction Reynolds number 2000 a bulk speed 23 % low, no-slip 12 % low. (2) Turbulent inflow. (3) The return path. (4) No lattice-Boltzmann airfoil force of ours has been compared with a measurement.

**Proposed steps, each a stop point.** (1) Channel at friction Reynolds number 2000 on the GPU: bulk speed within 5 %. (2) NASA's wall-mounted hump: length of the separated zone within 10 % (RANS: about 35 % too long). (3) One-way box on the NACA 4412 at 13.87 degrees against Coles and Wadcock's profiles: momentum thickness at 84 to 95 % chord within 5 % (RANS code: 13 to 15 % low). (4) Both ways; then angles past the stall.

**Scope.** The user limited the lattice-Boltzmann solvers to geometry consistency on 11 Dec, so starting needs the user's word.
