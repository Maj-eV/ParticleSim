# TODO
Rozszerzyć o:
- szerokie SIMD
- drzewiasta struktura składowania cząstek

PRZY DUZEL LICZBIE CZĄSTEK MOZE NIE BYĆ ZACHOWANIA ENERGII W UKŁADZIE ( wybuchło )


## Long SIMD

### Data
In vectorized simulation data sits in triplets of vectors where each vector in triplet is equal to one axis value.
SimdEnv is a structure that holds all vectors.

We have 3 triplets:
- position
- velocity
- acceleration

Detail of a particle are passed from ParticleData structure.

Components of ParticleData:
- sigma
- epsilon
- mass
