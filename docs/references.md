# References
Publications and textbooks for each script, in the same order as in the [README](../README.md).
The scripts can be understood without them.
They are meant for reading more about a topic, or for finding out where an idea comes from.

If there is a free version on arXiv, it is linked after the publication.

## Textbooks
- **D. J. Tannor, *Introduction to Quantum Mechanics: A Time-Dependent Perspective*** (University Science Books, 2007), ISBN 978-1-891389-23-8.
  Quantum mechanics from the point of view of moving wave packets, with a chapter on numerical methods.
  A good companion for all scripts that propagate a wave function.
- **C. J. Joachain, N. J. Kylstra and R. M. Potvliege, *Atoms in Intense Laser Fields*** (Cambridge University Press, 2012), ISBN 978-0-521-79301-8.
  The theory behind high harmonic generation, attosecond pulses and the ionization of atoms.
- **Z. Chang, *Fundamentals of Attosecond Optics*** (CRC Press, 2011), [doi:10.1201/b10402](https://doi.org/10.1201/b10402).
  How attosecond pulses are generated and measured, closer to the experiment.
- **H.-P. Breuer and F. Petruccione, *The Theory of Open Quantum Systems*** (Oxford University Press, 2002), ISBN 978-0-19-852063-4.
  The standard book on density matrices and the Lindblad equation.
- **J. K. Asbóth, L. Oroszlány and A. Pályi, *A Short Course on Topological Insulators*** (Springer, 2016), [doi:10.1007/978-3-319-25607-8](https://doi.org/10.1007/978-3-319-25607-8), [arXiv:1509.02295](https://arxiv.org/abs/1509.02295).
  Berry phase, Chern number and edge states with simple lattice models, written for master's and PhD students.

## Tight-binding models
- A. H. Castro Neto, F. Guinea, N. M. R. Peres, K. S. Novoselov and A. K. Geim, *The electronic properties of graphene*, [Rev. Mod. Phys. 81, 109 (2009)](https://doi.org/10.1103/RevModPhys.81.109), [arXiv:0709.1163](https://arxiv.org/abs/0709.1163).
  Review that starts with the tight-binding model of the script and continues with the Dirac points and edge states.

## Two-level system
- J. H. Shirley, *Solution of the Schrödinger Equation with a Hamiltonian Periodic in Time*, [Phys. Rev. 138, B979 (1965)](https://doi.org/10.1103/PhysRev.138.B979).
  Uses Floquet theory to turn the two-level system in a strong field into a problem with a time-independent matrix.
- M. Bukov, L. D'Alessio and A. Polkovnikov, *Universal high-frequency behavior of periodically driven systems: from dynamical stabilization to Floquet engineering*, [Adv. Phys. 64, 139 (2015)](https://doi.org/10.1080/00018732.2015.1055918), [arXiv:1407.4803](https://arxiv.org/abs/1407.4803).
  Review of the high-frequency approximation, which also appears in the scripts on the Hubbard dimer and on graphene in circularly polarized light.

## Hubbard dimer
- J. R. Schrieffer and P. A. Wolff, *Relation between the Anderson and Kondo Hamiltonians*, [Phys. Rev. 149, 491 (1966)](https://doi.org/10.1103/PhysRev.149.491).
  The two-page paper that gave the transformation its name.
- S. Bravyi, D. P. DiVincenzo and D. Loss, *Schrieffer-Wolff transformation for quantum many-body systems*, [Ann. Phys. 326, 2793 (2011)](https://doi.org/10.1016/j.aop.2011.06.004), [arXiv:1105.0675](https://arxiv.org/abs/1105.0675).
  A systematic and mathematically careful treatment, also for higher orders.
- J. H. Mentink, K. Balzer and M. Eckstein, *Ultrafast and reversible control of the exchange interaction in Mott insulators*, [Nat. Commun. 6, 6708 (2015)](https://doi.org/10.1038/ncomms7708), [arXiv:1407.4761](https://arxiv.org/abs/1407.4761).
  Predicts for extended systems what the script shows for two sites: a laser can reverse the sign of the exchange interaction.
- S. Kitamura, T. Oka and H. Aoki, *Probing and controlling spin chirality in Mott insulators by circularly polarized laser*, [Phys. Rev. B 96, 014406 (2017)](https://doi.org/10.1103/PhysRevB.96.014406), [arXiv:1703.04315](https://arxiv.org/abs/1703.04315).
  Helpful after exercise 6, because it treats the new interaction in circularly polarized light.

## Pump-probe spectroscopy
- D. Manzano, *A short introduction to the Lindblad master equation*, [AIP Adv. 10, 025106 (2020)](https://doi.org/10.1063/1.5115323), [arXiv:1906.04478](https://arxiv.org/abs/1906.04478).
  Derives the Lindblad equation without assuming previous knowledge, with a two-level system as the example.
- G. Lindblad, *On the generators of quantum dynamical semigroups*, [Commun. Math. Phys. 48, 119 (1976)](https://doi.org/10.1007/BF01608499).
  The original publication, which is rather mathematical.
- N. A. Kurnit, I. D. Abella and S. R. Hartmann, *Observation of a Photon Echo*, [Phys. Rev. Lett. 13, 567 (1964)](https://doi.org/10.1103/PhysRevLett.13.567).
  The experiment behind exercise 6.

## Graphene in circularly polarized light
- F. D. M. Haldane, *Model for a Quantum Hall Effect without Landau Levels: Condensed-Matter Realization of the "Parity Anomaly"*, [Phys. Rev. Lett. 61, 2015 (1988)](https://doi.org/10.1103/PhysRevLett.61.2015).
  Introduces the model that also describes graphene in the light at high frequencies.
- T. Oka and H. Aoki, *Photovoltaic Hall effect in graphene*, [Phys. Rev. B 79, 081406 (2009)](https://doi.org/10.1103/PhysRevB.79.081406), [arXiv:0807.4767](https://arxiv.org/abs/0807.4767).
  Predicts that circularly polarized light opens a gap in graphene and causes a Hall effect.
- T. Fukui, Y. Hatsugai and H. Suzuki, *Chern Numbers in Discretized Brillouin Zone: Efficient Method of Computing (Spin) Hall Conductances*, [J. Phys. Soc. Jpn. 74, 1674 (2005)](https://doi.org/10.1143/JPSJ.74.1674), [arXiv:cond-mat/0503172](https://arxiv.org/abs/cond-mat/0503172).
  The numerical method that the script uses for the Chern number.
- J. W. McIver et al., *Light-induced anomalous Hall effect in graphene*, [Nat. Phys. 16, 38 (2020)](https://doi.org/10.1038/s41567-019-0698-y), [arXiv:1811.03522](https://arxiv.org/abs/1811.03522).
  Measures such a Hall effect in graphene during a femtosecond laser pulse.

## High harmonic generation
- P. B. Corkum, *Plasma perspective on strong field multiphoton ionization*, [Phys. Rev. Lett. 71, 1994 (1993)](https://doi.org/10.1103/PhysRevLett.71.1994).
  Explains high harmonics with the classical motion of the electron, which is now called the three-step model.
- M. Lewenstein, P. Balcou, M. Y. Ivanov, A. L'Huillier and P. B. Corkum, *Theory of high-harmonic generation by low-frequency laser fields*, [Phys. Rev. A 49, 2117 (1994)](https://doi.org/10.1103/PhysRevA.49.2117).
  The quantum mechanical version of this model, including a correction to the classical cutoff.
- A. Alvermann and H. Fehske, *High-order commutator-free exponential time-propagation of driven quantum systems*, [J. Comput. Phys. 230, 5930 (2011)](https://doi.org/10.1016/j.jcp.2011.04.006), [arXiv:1102.5071](https://arxiv.org/abs/1102.5071).
  Derives the method behind *magnus_4* and *magnus_4_pade*, and similar methods of higher order.

## Attosecond pulses
- P. M. Paul et al., *Observation of a Train of Attosecond Pulses from High Harmonic Generation*, [Science 292, 1689 (2001)](https://doi.org/10.1126/science.1059413).
  Shows that the harmonics form a train of pulses with a length of 250 as.
- M. Hentschel et al., *Attosecond metrology*, [Nature 414, 509 (2001)](https://doi.org/10.1038/35107000).
  Uses single pulses, generated with a laser pulse of only a few cycles.
- F. Krausz and M. Ivanov, *Attosecond physics*, [Rev. Mod. Phys. 81, 163 (2009)](https://doi.org/10.1103/RevModPhys.81.163).
  Extensive review of the whole field.
- Y. Mairesse et al., *Attosecond Synchronization of High-Harmonic Soft X-rays*, [Science 302, 1540 (2003)](https://doi.org/10.1126/science.1090277).
  Measures that the harmonics are not emitted at the same time, which is the attochirp in the script.
- M. D. Feit, J. A. Fleck and A. Steiger, *Solution of the Schrödinger equation by a spectral method*, [J. Comput. Phys. 47, 412 (1982)](https://doi.org/10.1016/0021-9991%2882%2990091-2).
  The split-operator method with Fourier transforms.

## Attosecond streaking
- J. Itatani et al., *Attosecond Streak Camera*, [Phys. Rev. Lett. 88, 173903 (2002)](https://doi.org/10.1103/PhysRevLett.88.173903).
  The idea of the method.
- E. Goulielmakis et al., *Direct Measurement of Light Waves*, [Science 305, 1267 (2004)](https://doi.org/10.1126/science.1100866).
  Measures the oscillation of a laser field with a streaking trace.
- Y. Mairesse and F. Quéré, *Frequency-resolved optical gating for complete reconstruction of attosecond bursts*, [Phys. Rev. A 71, 011401 (2005)](https://doi.org/10.1103/PhysRevA.71.011401).
  Reconstructs pulses of any shape from the whole trace, based on the semiclassical model from exercise 4.
- M. Schultze et al., *Delay in Photoemission*, [Science 328, 1658 (2010)](https://doi.org/10.1126/science.1189401).
  Measures a time shift of about 20 as between electrons from two orbitals of neon, see exercise 7.
- R. Pazourek, S. Nagele and J. Burgdörfer, *Attosecond chronoscopy of photoemission*, [Rev. Mod. Phys. 87, 765 (2015)](https://doi.org/10.1103/RevModPhys.87.765).
  Review that explains where these time shifts come from.

## Hydrogen atom
- M. Nurhuda and F. H. M. Faisal, *Numerical solution of time-dependent Schrödinger equation for multiphoton processes: A matrix iterative method*, [Phys. Rev. A 60, 3125 (1999)](https://doi.org/10.1103/PhysRevA.60.3125).
  The numerical method that the script uses.
