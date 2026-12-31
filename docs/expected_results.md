# Expected results of the exercises
Use this page to check your own results.
It contains numbers and short observations, but not the way to get there.
Try an exercise first, because some of the observations answer its questions.

The numbers belong to the parameters given in the exercises, all others are as in the scripts.
Small deviations are normal if you use a different grid or time step.

## Tight-binding models
**One-band model**
1. **Open chain:** the largest energy for *L* = 16 is 1.966 instead of 2, and no energy appears twice.
   The eigenstates are standing waves, sin(π*nR*/(*L* + 1)) with the sites *R* = 1, …, *L*.
2. **Second neighbors:** *ε*(*k*) = 2 cos *k* + 2*t*₂ cos 2*k*.
   The real-space Hamiltonian agrees up to rounding errors.
3. **Histogram:** the largest values are at the edges of the band, at ±2, where the group velocity vanishes.
   With 40 bins, the outermost ones contain about 6 times as many states as the ones in the middle.

**Two-band model**
1. **Folding:** *k* and *k* + π of the long chain end up at the same *k*.
2. **Gap:** for *v* = 1 and *w* = 0.5, the gap is 1.
3. **Open chain:** the two states in the gap appear for *v* < *w*.
   They are localized at the two ends, one on the A sites and the other on the B sites.
   For *v* = 0.5, *w* = 1 and 20 cells, their energies are ±7 · 10⁻⁷, and their probability decreases by a factor of 4 from cell to cell.

**Graphene**
1. **Slope:** √3/2 in all directions.
2. **Different on-site energies:** the gap is 2*Δ* at *K* and *K'*.
   Close to them, the bands are ±√(*Δ*² + 3*q*²/4), as for particles with a mass.
3. **Phase of *g*:** it changes by 2π around both points, but in opposite directions.
   If one hopping is changed slightly, the points where the bands touch move, but they do not disappear.

## Two-level system
1. **Rotating frame:** the transformation back changes the sign of the state after one period, which corresponds to a shift of the quasienergies by *ω*/2.
2. **Width of the resonance:** the height is 1/(2*B*₀) and the full width at half maximum is 1.53 *B*₀.
   This gives 10 and 0.077 for *B*₀ = 0.05, and 2.5 and 0.31 for *B*₀ = 0.2.
3. **Rabi oscillations:** on resonance, the spin is flipped completely, and one oscillation takes 10 periods of the field.
   For *ω*₀ = 0.95 *ω*, the probability reaches only 0.8, and one oscillation takes 8.9 periods.
   The frequency is the difference of the two quasienergies.
4. **Linear polarization:** the resonance is at *ω*₀ = 0.977 *ω*, and the formula gives 0.978 *ω*.
   At the spike close to 1.94, the quasienergies cross without a gap at the border between 0 and *ω*, so the lower and the upper one only change their names.
5. **High-frequency approximation:** the largest deviation from the numerical quasienergies is about 2 · 10⁻⁴.
   The Bessel function vanishes at *B*₀ = 1.20 and 2.76.
   There, the precession around the static field stops.
6. **Hellmann-Feynman theorem:** both methods agree, for example 0.098 for *ω*₀ = 1.02 *ω*.
7. **Two spins:** there are three resonances, at *ω* − *J*/2, *ω* and *ω* + *J*/2.
   At the one in the middle, both spins are flipped together by two photons.

## Hubbard dimer
1. **Exact solution:** the energies are 0, *U* and (*U* ± √(*U*² + 16))/2.
   For *U* = 10, *J* = 0.385.
2. **Next order:** *J* ≈ 4/*U* − 16/*U*³.
   For *U* = 10, the next term is 0.016 and the error is 0.0148.
3. **Resonance:** the formula diverges at *ω* = *U*, the exact *J* does not.
   At *ω* = 9.5, it gives 0.83 instead of 0.56, and at *ω* = 12, it gives 0.25 instead of 0.22.
   The singlet and a doubly occupied state form an avoided crossing at *ω* ≈ 10.4 with a gap of 0.95.
   *J* jumps there, because the other one of the two states becomes the one that is most similar to the singlet.
4. **Two different sites:** for *U* = 10 and *Δ* = 5, the formula gives 0.533 and the exact energies give 0.493.
5. **Laser pulse:** the double occupation is at most 7 % and not larger after the pulse than without a laser, so the pulse does not leave the system excited.
   The spins are rotated by 3.80, compared to 7.56 without the laser.
6. **Three sites:** the new interaction is proportional to **S**₁ · (**S**₂ × **S**₃).
   The time-reversal symmetry has to be broken, and the sign changes with the direction of the rotation.
   Without light, the lowest energy belongs to two pairs of states, which differ in the sign of this product.
   With light, they split by about 6 · 10⁻⁴ for *U* = 10, *ω* = 16 and *A* = 0.5 (vector potential times the distance of the sites).

## Pump-probe spectroscopy
1. **Relaxation and dephasing:** *T*₂ = 2*T*₁ is only reached without pure dephasing, *γ* = 0.
2. **Rabi oscillations:** the occupation oscillates for *Ω* > |1/*T*₂ − 1/*T*₁|/2 = 0.002 / fs.
   The oscillation decays with the rate (1/*T*₁ + 1/*T*₂)/2 = 0.003 / fs.
3. **Line width:** for a weak laser, the full width at half maximum is 2/*T*₂ = 0.01 / fs.
   A strong laser makes the line wider by the factor √(1 + *Ω*²*T*₁*T*₂), for example 0.024 / fs for *Ω* = 0.005 / fs and 0.09 / fs for *Ω* = 0.02 / fs.
4. **Time resolution:** the signal decays with *T*₁ as soon as the pulses do not overlap any more.
   This is the case after about 60 fs, 150 fs and 300 fs for the three pulse lengths.
   At shorter delays, the decay seems to be slower than it is.
5. **Ramsey fringes:** the signal oscillates with the detuning, so one oscillation takes 314 fs, and it still decays with *T*₂.
   The period of the oscillation tells you the distance between the laser frequency and the energy of the excited state.
6. **Photon echo:** without the second pulse, the average coherence disappears within about 150 fs.
   With it, the coherence returns close to *t* = 2*τ*, about 12 fs earlier because it is damped with *T*₂ at the same time.
   The height is about 0.49 exp(−2*τ*/*T*₂), so it measures *T*₂ although the energies are different.

## Graphene in circularly polarized light
1. **Gap at the Dirac point:** with a hopping of 2.7 eV and *a* = 2.46 Å, *ħω* = 0.2 eV needs *E*₀ ≈ 4 · 10⁷ V/m, and *ħω* = 1.5 eV needs 7 · 10⁸ V/m.
2. **Linear polarization:** there is a gap at *K* and *K'*, but no gap in the whole Brillouin zone.
   The points where the bands touch only move along *k*ₓ, by 0.38/*a* for *A*₀ = 2.
   Linear polarization does not break the time-reversal symmetry.
3. **Competition of both gaps:** one of the two gaps grows with *Δ*, the other one becomes smaller and closes at *Δ* = 0.263.
   Above this value, the Chern number is 0.
   The direction of the rotation determines at which of the two points this happens.
4. **High-frequency approximation:** the energies agree within 0.024 for *ω* = 8 and within 0.004 for *ω* = 20.
   The commutator describes a hopping between second neighbors.
5. **Lower frequency:** additional gaps of 0.20 open at the quasienergies ±*ω*/2 = ±2, and the gap at 0 is 0.33.
   The Chern number is ±3.
   Each edge has one state in the gap at 0 and two in the gap at *ω*/2, which move in the opposite direction.
   The Chern number is only the difference between the gaps above and below a band.
6. **Motion at the edge:** for *ω* = 8 and *A*₀ = 2, the wave packet moves along the edge in one direction with a velocity of about 0.25.
   It goes around corners and around a missing atom, and it is not reflected.
   The part of the packet that does not belong to the edge states spreads into the bulk.

## High harmonic generation
1. **Plateau and cutoff:** the Keldysh parameter is 1.17 and the cutoff is at the order 21.3.
   The harmonics between the 7th and the 23rd order have similar intensities, within a factor of about 5.
   Halving *ω* moves the cutoff to the order 111, doubling *E*₀ only to 56.
   A much stronger field ionizes the atom before the maximum of the pulse is reached.
2. **Perturbation theory:** from *E*₀ = 0.05 to 0.1, the intensities of the 3rd, 5th and 7th order grow by factors of about 39, 760 and 12600 (expected: 64, 1024 and 16384).
   From 0.1 to 0.2, the factors are only about 13, 270 and 5500, so it does not hold any more.
   The small peak is at the order 1.9, close to the distance between the ground state and the first excited state, 1.85 *ω*.
3. **Classical electron:** the maximum is 3.173 *U*ₚ, for a start at 18° after the maximum of the field.
   The electron returns at 252°.
4. **Even harmonics:** they appear with intensities similar to those of the odd ones, the 2nd order is even slightly stronger than the 3rd.
5. **Convergence:** compared with *magnus_4_pade*, the harmonics of the plateau differ by up to 30 %, 7 % and 2 % for the three time steps.
   About 10⁵ time steps would be needed for the accuracy of *magnus_4_pade* with nt = 3201.
   With the larger region, the intensity continues to drop above the 30th order, and is up to 6 million times smaller around the 39th order.
   The background in the smaller region comes from electrons that are reflected at its ends.

## Attosecond pulses
1. **Filter:** the shortest pulse has 190 as, for a width between 5 and 6.
   With a width of 3, it has 248 as, because too few frequencies are left.
   With a width of 7, it has 204 as, because of the attochirp.
2. **Attochirp:** the photon energy increases by about 64 orders per fs (0.088 in atomic units) for the strongest pulse.
   The time-frequency plot gives 65 orders per fs.
3. **Compression:** *β* ≈ 12 reduces the pulse from 192 as to about 120 as, close to the shortest possible one (122 as).
   This is the inverse of the slope from exercise 2, 1/0.088 = 11.3.
4. **Carrier-envelope phase:** close to the cutoff, there is a single pulse for *φ* between about π/4 and 3π/4, with the highest intensity at π/2.
   At 0 and π, there are two pulses with similar intensities.
   In the plateau, there are at least two pulses for every *φ*.
5. **Two colors:** there is only one strong pulse in each cycle, and even and odd harmonics have similar intensities.
   The relative phase determines which of the two half cycles is suppressed.
6. **Longer wavelength:** the cutoff moves from the order 60 to 149, or from 93 eV to 162 eV.
   The attochirp in the middle of the plateau, measured as the change of the return time with the photon energy, is proportional to *ω*.
   It decreases from 11.0 to 7.8 in atomic units, the classical electrons predict 10.9 and 7.7.
   This was calculated with *x_max* = 122 and *x_absorb* = 61.

## Attosecond streaking
1. **Variance:** the mean frequency at the time *t* is *Ω*₀ + *βσ*_Ω² *t*/*σ*ₜ².
   With it, the covariance of time and frequency is *βσ*_Ω², which gives the term that is linear in the field.
2. **Sign of the chirp:** the wide and the narrow parts of the trace are exchanged.
   At the maximum of the laser field, the standard deviation of the momentum is 0.07 for *β* = −11 and 0.17 for *β* = 11.
   A single delay is not enough, because it does not separate the contributions of the length, the chirp and the spectrum.
3. **Field strength:** the distribution is wider by 0.2 %, 0.7 %, 2.3 % and 7.9 % for *E*₀ = 0.0025, 0.005, 0.01 and 0.02.
   The shortest pulses that can be measured are about 300, 210, 150 and 110 as.
4. **Semiclassical model:** the trace looks almost the same, and the fit gives 122 as and 193 as.
   The mean momentum is larger by 0.03, because the model neglects that slower electrons are more likely to be released.
5. **Long pulses:** there are five lines at a distance of *ω* = 0.057 in energy, which corresponds to the absorption or emission of laser photons.
   They hardly depend on the delay, so there is no information about the time any more.
6. **Two pulses:** a second, weaker curve follows *p*₀ − *A*(*τ* + *T*/2), where *T* is the length of an optical cycle.
   Where both curves overlap, they interfere, and the lines have a distance of about 2*ω* = 0.114 in energy.
7. **Time delay:** *δ* is about −13, −9, −7 and −5 as for *Ω*₀ = 2.5, 3, 3.5 and 4, and 0 in the semiclassical model.
   The difference comes from the potential of the atom, which acts on the electron while it leaves.
   Faster electrons are less affected.

## Hydrogen atom
1. **Fermi's golden rule:** the ionization probability is 1.59 % for *E*₀ = 0.05 and 6.20 % for *E*₀ = 0.1, the simulation gives 1.61 % and 6.28 %.
   For the pulse in the script, it is 99.8 % instead of 99.4 %.
2. **Two photons:** the electron ends up mainly in the channel *ℓ* = 2.
   The probability grows from 0.26 % to 3.7 %, by a factor of 14.
   For two photons, it should be proportional to *E*₀⁴, which gives a factor of 16.
3. **Plateau:** the cutoff is at the order 13.8.
   The harmonics from the 3rd to the 13th order differ by a factor of about 10, and those above drop quickly.
   About 93 % of the electron stays in the ground state, and the rest is distributed over many channels.
4. **Convergence:** with lmax = 4 and 6, the 5th order is wrong by factors of about 17 and 3, with lmax = 8 by 7 %.
   The occupation of the last channel should be much smaller than that of the others.
   With lmax = 4, 6 and 8, it is about 1 %, almost as large as in the other excited channels, and with lmax = 12, it is 0.1 %.
5. **Richardson extrapolation:** with four thirds of the finer result minus one third of the coarser one, the leading errors cancel.
   The largest error of the acceleration decreases from 0.17 % to 0.005 % of its maximum, and the harmonics change by about 1 % or less.
   A grid with the same precision would need about 6 times as many points in space and in time, which takes about 35 times as long.
6. **Iterations:** the average is 8.1 for the pulse in the script.
   It increases to 9.3 with twice the time step, and decreases to 7.3 with half the time step and to 5.4 with *E*₀ = 0.1.
   In the geometric series, each term is smaller than the previous one by a factor proportional to *A*(*t*) Δ*t*.
7. **Matrix elements:** the result is given in the script in the section *Coupling to the laser*.
