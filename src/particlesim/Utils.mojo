import std.math
from particleClass import Particle

def vector_length(coordinates: SIMD[.float32, 4]) -> Float32:
    return std.math.sqrt((coordinates**2).reduce_add())

def get_distance(p1: Particle, p2: Particle) -> Float32:
    var pos1 = p1.get_position()
    var pos2 = p2.get_position()
    var delta = pos1 - pos2
    return vector_length(delta)
