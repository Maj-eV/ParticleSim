from .longSIMDSimulation import ParticleData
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

# PHYSICS UTILS

def lj_block[width: Int](
    xi:Float32, yi:Float32, zi:Float32,
    px: SIMD[DType.float32, width],
    py: SIMD[DType.float32, width],
    pz: SIMD[DType.float32, width],
    params: ParticleData,
    mask: SIMD[DType.bool, width]
) -> Tuple[
    SIMD[DType.float32, width],
    SIMD[DType.float32, width],
    SIMD[DType.float32, width],
    SIMD[DType.float32, width]
]:
    var dx = xi - px
    var dy = yi - py
    var dz = zi - pz

    var r2 = dx * dx + dy * dy + dz * dz
    var r_cut = Float32(3.0) * params.sigma
    var r_cut2 = r_cut * r_cut
    var active_mask = mask & r2.gt(Float32(0.0)) & r2.lt(r_cut2)

    var safe_r2 = max(r2, Float32(0.5)*params.sigma*params.sigma)
    var sr2 = (params.sigma * params.sigma) / safe_r2
    var sr6 = sr2 * sr2 * sr2
    var sr12 = sr6 * sr6

    comptime INV_RC6: Float32 = 1.0 / 729.0
    comptime INV_RC12: Float32 = INV_RC6 * INV_RC6
    var raw_energy = Float32(4.0) * params.epsilon * ((sr12 - sr6) - (INV_RC12 - INV_RC6))
    var force_mag = Float32(24.0) * params.epsilon * (Float32(2.0) * sr12 - sr6) / safe_r2

    var fx = active_mask.select(force_mag * dx, Float32(0.0))
    var fy = active_mask.select(force_mag * dy, Float32(0.0))
    var fz = active_mask.select(force_mag * dz, Float32(0.0))
    var energy = active_mask.select(raw_energy, Float32(0.0))

    return (fx, fy, fz, energy)