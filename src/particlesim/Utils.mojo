import std.math
from particleClass import Particle

def vector_length(coordinates: SIMD[.float32, 4]) -> Float32:
    return std.math.sqrt((coordinates**2).reduce_add())

def get_distance(p1: Particle, p2: Particle) -> Float32:
    var pos1 = p1.get_position()
    var pos2 = p2.get_position()
    var delta = pos1 - pos2
    return vector_length(delta)

def get_dist_vector(p1:Particle, p2:Particle) -> SIMD[.float32, 4]:
    var pos1 = p1.get_position()
    var pos2 = p2.get_position()
    return pos1 - pos2

def get_normal_vector(p1:Particle, p2:Particle) -> SIMD[.float32, 4]:
    return get_dist_vector(p1,p2)/get_distance(p1,p2)

def lennard_jones(p1: Particle, p2: Particle,*,force:Bool = False) -> Float32:
    var elem1 = p1.get_element_type()
    var elem2 = p2.get_element_type()
    var s1 = elem1.get_sigma()
    var s2 = elem2.get_sigma()
    var e1 = elem1.get_epsilon()
    var e2 = elem2.get_epsilon()
    var avg_sigma = (s1+s2)/2
    var geo_avg_epsilon = std.math.sqrt(e1*e2)
    var distance = get_distance(p1, p2)
    var pos_force = (avg_sigma/distance)**12
    var neg_force = (avg_sigma/distance)**6
    return 4 * geo_avg_epsilon * (pos_force - neg_force) if not force else 24 * geo_avg_epsilon * (neg_force - pos_force) * 1/distance