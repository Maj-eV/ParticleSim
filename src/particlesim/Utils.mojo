import std.math
from .particleClass import Particle
from std.memory import Pointer
from std.origin import ImmutAnyOrigin, MutAnyOrigin
from raylib.types import Color, Material, Matrix, Mesh, Shader, MaterialMap
from raylib.models import gen_mesh_sphere, unload_mesh
from raylib.c import (
    DrawMeshInstanced,
    GetShaderLocation,
    GetShaderLocationAttrib,
    LoadMaterialDefault,
    LoadShaderFromMemory,
    UnloadMaterial,
    SetShaderValue
)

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
    var total = pos1 - pos2
    total[3] = 0
    return total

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
    # if distance > avg_sigma * 2.5:
    #     return 0.0
    # var min_dist = avg_sigma * 0.55
    # var safe_clamp = max(distance, min_dist)
    var pos_force = (avg_sigma/distance)**12
    var neg_force = (avg_sigma/distance)**6
    return 4 * geo_avg_epsilon * (pos_force - neg_force) if not force else 24 * geo_avg_epsilon * (2*neg_force-1) * neg_force/distance

def simple_wall_collision(box_size: Float32, mut p1: Particle):
    var coords = p1.get_position()
    var vel = p1.v_direction()
    var limit = box_size - 0.5 * p1.get_sigma()

    for axis in range(3):
        if coords[axis] > limit:
            coords[axis] = max(-limit, 2.0 * limit - coords[axis])
            if vel[axis] > 0.0:
                vel[axis] = -vel[axis]
        elif coords[axis] < -limit:
            coords[axis] = min(limit, -2.0 * limit - coords[axis])
            if vel[axis] < 0.0:
                vel[axis] = -vel[axis]

    p1.set_pos(coords)
    p1.set_vel_vector(vel)


# GRAPHIC UTILS

comptime SHADER_LOC_MATRIX_MVP: Int = 6
comptime SHADER_LOC_MATRIX_MODEL: Int = 9

comptime VS_INSTANCED = """
#version 330
in vec3 vertexPosition;
in vec3 vertexNormal;
in mat4 instanceTransform;

uniform mat4 mvp;
out vec3 fragNormal;

void main() {
    fragNormal = vertexNormal;
    gl_Position = mvp * instanceTransform * vec4(vertexPosition, 1.0);
}
"""

comptime FS_INSTANCED = """
#version 330
in vec3 fragNormal;
uniform vec4 colDiffuse;
out vec4 finalColor;

void main() {
    vec3 lightDir = normalize(vec3(0.5, 1.0, 0.7));
    float diff = max(dot(normalize(fragNormal), lightDir), 0.25);
    finalColor = vec4(colDiffuse.rgb * diff, colDiffuse.a);
}
"""


def _cstr_ptr(mut s: String) -> Pointer[UInt8, origin=ImmutAnyOrigin]:
    return rebind[Pointer[UInt8, origin=ImmutAnyOrigin]](
        Pointer(to=s.unsafe_ptr()[unsafe_offset=0])
    )


def make_instance_matrix(
    radius: Float32, x: Float32, y: Float32, z: Float32
) -> Matrix:
    var m = Matrix()
    
    m.m0 = radius
    m.m5 = radius
    m.m10 = radius
    m.m15 = 1.0
    m.m12 = x
    m.m13 = y
    m.m14 = z
    return m


struct InstancedSphere:
    var mesh: Mesh
    var material: Material

    def __init__(out self, mesh: Mesh, material: Material):
        self.mesh = mesh
        self.material = material

    def draw(self, transforms: List[Matrix]):
        if len(transforms) == 0:
            return
        DrawMeshInstanced(
            self.mesh,
            self.material,
            Pointer(to=transforms[0]),
            Int32(len(transforms)),
        )

    def unload(self):
        unload_mesh(self.mesh)
        UnloadMaterial(self.material)


def build_instanced_sphere(
    color: Color,
    rings: Int32 = 8,
    slices: Int32 = 8,
) -> InstancedSphere:
    # 1. Jednostkowa siatka kuli wysyłana raz do VRAM
    var mesh = gen_mesh_sphere(1.0, rings, slices)

    # 2. Kompilacja shadera obsługującego tablicę macierzy instanceTransform
    var vs = String(VS_INSTANCED)
    var fs = String(FS_INSTANCED)
    var mvp_name = String("mvp")
    var attr_name = String("instanceTransform")

    var shader = LoadShaderFromMemory(_cstr_ptr(vs), _cstr_ptr(fs))
    shader.locs[SHADER_LOC_MATRIX_MVP] = Int(GetShaderLocation(
        shader, _cstr_ptr(mvp_name)
    ))
    shader.locs[SHADER_LOC_MATRIX_MODEL] = Int(GetShaderLocationAttrib(
        shader, _cstr_ptr(attr_name)
    ))

    # 3. Materiał z podpiętym shaderem i kolorem cząstek
    var material = LoadMaterialDefault()
    material.shader = shader

    var map0 = rebind[Pointer[MaterialMap, origin=MutAnyOrigin]](material.maps)
    map0[].color = color

    return InstancedSphere(mesh, material)