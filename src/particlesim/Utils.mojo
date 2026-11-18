import std.math
from .particleClass import Particle

def vector_length(coordinates: SIMD[DType.float32, 4]) -> Float32:
    return std.math.sqrt((coordinates**2).reduce_add())

def get_distance(p1: Particle, p2: Particle) -> Float32:
    var pos1 = p1.get_position()
    var pos2 = p2.get_position()
    var delta = pos1 - pos2
    delta[3] = 0
    return vector_length(delta)

def get_dist_vector(p1:Particle, p2:Particle) -> SIMD[DType.float32, 4]:
    var pos1 = p1.get_position()
    var pos2 = p2.get_position()
    return pos1 - pos2

def get_normal_vector(p1:Particle, p2:Particle) -> SIMD[DType.float32, 4]:
    if get_distance(p1,p2) == 0:
        return SIMD[DType.float32, 4](0.0, 0.0, 0.0, 0.0)
    return get_dist_vector(p1,p2)/get_distance(p1,p2)

def lennard_jones(p1: Particle, p2: Particle,*,force:Bool = False) -> Float32:
    var s1 = p1.get_sigma()
    var s2 = p2.get_sigma()
    var e1 = p1.get_epsilon()
    var e2 = p2.get_epsilon()
    var avg_sigma = (s1+s2)/2
    var geo_avg_epsilon = std.math.sqrt(e1*e2)
    var distance = get_distance(p1, p2)
    if distance > avg_sigma * 2.5:
        return 0.0
    var min_dist = avg_sigma * 0.55
    var safe_clamp = max(distance, min_dist)
    var pos_force = (avg_sigma/distance)**12
    var neg_force = (avg_sigma/distance)**6
    return 4 * geo_avg_epsilon * (pos_force - neg_force) if not force else 24 * geo_avg_epsilon * (neg_force - pos_force) * 1/safe_clamp

def simple_wall_collision(var box_size: Float32, mut p1: Particle):
    var coords: SIMD[DType.float32,4] = p1.get_position()
    var vel: SIMD[DType.float32,4] = p1.v_direction()
    var r_min:Float32 = 1.122 * p1.get_sigma()
    var r_min_extend: Float32 = 1.2*p1.get_sigma()
    if box_size - abs(coords[0]) <= r_min:
        vel[0]*=-1
        coords[0] = box_size - r_min_extend if coords[0]>0 else -(box_size-r_min_extend)
    if box_size - abs(coords[1]) <= r_min:
        vel[1]*=-1
        coords[1] = box_size - r_min_extend if coords[1]>0 else -(box_size-r_min_extend)
    if box_size - abs(coords[2]) <= r_min:
        vel[2]*=-1
        coords[2] = box_size - r_min_extend if coords[2]>0 else -(box_size-r_min_extend)
    p1.set_pos(coords)
    p1.set_vel_vector(vel)