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

def lennard_jones(p1: Particle, p2: Particle) -> Tuple[Float32, Float32]:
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
    return (4 * geo_avg_epsilon * (pos_force - neg_force), 24 * geo_avg_epsilon * (2*neg_force-1) * neg_force/distance)

def lennard_jones_pair(p1: Particle, p2: Particle) -> Tuple[Float32, SIMD[DType.float32, 4]]:
    var delta = p1.get_position() - p2.get_position()
    delta[3] = 0.0
    var r2 = (delta * delta).reduce_add()
    var avg_sigma = Float32(0.5) * (p1.get_sigma() + p2.get_sigma())
    var r_cut = Float32(3.0) * avg_sigma
    if r2 >= r_cut * r_cut or r2 == Float32(0.0):
        return (Float32(0.0), SIMD[DType.float32, 4](0.0, 0.0, 0.0, 0.0))

    var e1 = p1.get_epsilon()
    var e2 = p2.get_epsilon()
    var geo_avg_epsilon = e1 if e1 == e2 else std.math.sqrt(e1 * e2)

    var s2 = (avg_sigma * avg_sigma) / r2
    var inv_r6 = s2 * s2 * s2
    var inv_r12 = inv_r6 * inv_r6

    comptime INV_RC6: Float32 = 1.0 / 729.0
    comptime INV_RC12: Float32 = INV_RC6 * INV_RC6
    var energy = Float32(4.0) * geo_avg_epsilon * ((inv_r12 - inv_r6) - (INV_RC12 - INV_RC6))
    var force_over_r = Float32(24.0) * geo_avg_epsilon * (Float32(2.0) * inv_r12 - inv_r6) / r2
    return (energy, force_over_r * delta)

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

def lj_wall_collision(box_size: Float32, mut p1: Particle) -> Float32:
    var coords = p1.get_position()
    var sigma_wall = Float32(0.5) * p1.get_sigma()
    var eps = p1.get_epsilon()
    var r_cut = Float32(1.122462) * sigma_wall  # 2^(1/6) * sigma_wall
    var d_min = Float32(0.15) * sigma_wall      # zabezpieczenie przed d <= 0

    var wall_force = SIMD[DType.float32, 4](0.0, 0.0, 0.0, 0.0)
    var wall_energy: Float32 = 0.0

    for axis in range(3):
        var d_plus = box_size - coords[axis]
        if d_plus < r_cut:
            var d = max(d_plus, d_min)
            var inv_r6 = (sigma_wall / d) ** 6
            var inv_r12 = inv_r6 * inv_r6
            var f_mag = Float32(24.0) * eps * (Float32(2.0) * inv_r12 - inv_r6) / d
            wall_force[axis] -= f_mag
            wall_energy += Float32(4.0) * eps * (inv_r12 - inv_r6) + eps

        var d_minus = box_size + coords[axis]
        if d_minus < r_cut:
            var d = max(d_minus, d_min)
            var inv_r6 = (sigma_wall / d) ** 6
            var inv_r12 = inv_r6 * inv_r6
            var f_mag = Float32(24.0) * eps * (Float32(2.0) * inv_r12 - inv_r6) / d
            wall_force[axis] += f_mag
            wall_energy += Float32(4.0) * eps * (inv_r12 - inv_r6) + eps

    p1.force += wall_force
    return wall_energy

def spring_wall_collision(box_size: Float32, mut p1: Particle) -> Float32:
    var coords = p1.get_position()
    var limit = box_size - Float32(0.5) * p1.get_sigma()
    var k: Float32 = 10000.0

    var wall_force = SIMD[DType.float32, 4](0.0, 0.0, 0.0, 0.0)
    var wall_energy: Float32 = 0.0

    for axis in range(3):
        if coords[axis] > limit:
            var d = coords[axis] - limit
            wall_force[axis] -= k * d
            wall_energy += Float32(0.5) * k * d * d
        elif coords[axis] < -limit:
            var d = -limit - coords[axis]
            wall_force[axis] += k * d
            wall_energy += Float32(0.5) * k * d * d

    p1.force += wall_force
    return wall_energy



# GRAPHIC UTILS

comptime SHADER_LOC_MATRIX_MVP: Int = 6
comptime SHADER_LOC_COLOR_DIFFUSE: Int = 12
comptime SHADER_LOC_VERTEX_INSTANCETRANSFORM: Int = 29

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
        s.as_c_string_slice().unsafe_ptr()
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


struct InstancedSphere(Copyable, Movable):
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
    var diff_name = String("colDiffuse")
    var attr_name = String("instanceTransform")

    var shader = LoadShaderFromMemory(_cstr_ptr(vs), _cstr_ptr(fs))
    if shader.locs != 0:
        var locs = Pointer[Int32, origin=MutAnyOrigin](
            unsafe_from_address=shader.locs
        )
        locs[unsafe_offset=SHADER_LOC_MATRIX_MVP] = GetShaderLocation(
            shader, _cstr_ptr(mvp_name)
        )
        locs[unsafe_offset=SHADER_LOC_COLOR_DIFFUSE] = GetShaderLocation(
            shader, _cstr_ptr(diff_name)
        )
        locs[unsafe_offset=SHADER_LOC_VERTEX_INSTANCETRANSFORM] = GetShaderLocationAttrib(
            shader, _cstr_ptr(attr_name)
        )

    # 3. Materiał z podpiętym shaderem i kolorem cząstek
    var material = LoadMaterialDefault()
    material.shader = shader

    if material.maps != 0:
        var map0 = Pointer[MaterialMap, origin=MutAnyOrigin](
            unsafe_from_address=material.maps
        )
        map0[].color = color

    return InstancedSphere(mesh, material)


#  Kazda komórka ma losową wielkość (moze być zerowa)
#  mamy cząstke X i wiemy w jakiej komórce leży (wiemy w jakiej komórce lezy kazda cząstka)
#  znamy początek kazdej komorki w wekrorze cząstek oraz jego dlugość
#  w zalezności od wielkosci gridu (jego brzegu) oznaczonego jako s mozeny zapisać indeksy komorek w gridzie jako:
#  top layer: to co w middle layer ale do kazdego indeksu dodajemy s^2
#  middle layer: i, i+1, i-1, i+s, i+s+1, i+s-1, i-s, i-s-1, i-s+1
#  bottom layer: to co w middle layer tylko od kazdego indeksu odejmujemy s^2
#  Jestesmy w stanie policzyć indeks kazdej komorki
#  ISTOTNE: Przy brzegach komorki mogą nie istnieć i przejdziemy do innego wiersza lub poziomu.
#           Trzeba znalezc jakies rozwiązanie na to ktore nie wygeneruje setek linijek kodu
#  Pod kadym indeksem mamy dane i jej początku i wielkości
#  Toretycznie jestesmy w stanie wyekstraktować dane cząstek potrzebnych
#  
#  Rozwiązanie do zaimplementowania w praktyce
#  DODATKOWO: Sprawdz czy da sie skrocic kodowo ekstraksce potrzebnych indeksow komorek
