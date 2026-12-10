import sqlite3
from dataclasses import dataclass

@dataclass
class Particle:
    name: str
    mass: float
    crit_temp:float
    crit_press: float
    color_hex: str

def init_table(db_path: str = "particle.db", table_name:str = "PARTICLES") -> None:
    with sqlite3.connect(db_path) as conn:
        conn.execute(f"""
                     CREATE TABLE IF NOT EXISTS {table_name} (
                         PARTICLE_ID INTEGER PRIMARY KEY,
                         NAME TEXT NOT NULL,
                         MASS REAL NOT NULL CHECK(MASS > 0),
                         CRIT_T REAL NOT NULL CHECK(CRIT_T > 0),
                         CRIT_P REAL NOT NULL CHECK(CRIT_P > 0),
                         COLOR TEXT NOT NULL DEFAULT '#1e90ff'
                     ) STRICT
                     """)

def add_particle(
    db_path:str,
    name:str,
    mass:float,
    crit_t:float,
    crit_p:float,
    color: str = "#1e90ff"    
) -> None:
    with sqlite3.connect(db_path) as conn:
        conn.execute("""
                     INSERT INTO PARTICLES (NAME,MASS,CRIT_T,CRIT_P,COLOR)
                     VALUES (:name, :mass, :crit_t, :crit_p, :color)
                     """,
                     {
                         "name":name,
                         "mass":mass,
                         "crit_t":crit_t,
                         "crit_p":crit_p,
                         "color":color
                     })
        
def get_particles(db_path:str,
                  name:str | None = None,
                  min_mass: float | None=None,
                  max_mass: float | None=None,
                  min_ct: float | None=None,
                  max_ct:float | None=None,
                  min_cp:float | None=None,
                  max_cp:float | None=None
) -> list[tuple]:
    conditions: list[str] = []
    params: dict[str, object] ={}
    
    if name is not None:
        conditions.append("NAME LIKE :name")
        params["name"] = f"%{name}%"
    if min_mass is not None:
        conditions.append("MASS >= :min_mass")
        params["min_mass"] = min_mass
    if max_mass is not None:
        conditions.append("MASS <= :max_mass")
        params["max_mass"] = max_mass
        
    if min_ct is not None:
            conditions.append("CRIT_T >= :min_ct")
            params["min_ct"] = min_ct
    if max_ct is not None:
        conditions.append("CRIT_T <= :max_ct")
        params["max_ct"] = max_ct
        
    if min_cp is not None:
            conditions.append("CRIT_P >= :min_cp")
            params["min_cp"] = min_cp
    if max_cp is not None:
        conditions.append("CRIT_P <= :max_cp")
        params["max_cp"] = max_cp
    
    query = "SELECT NAME, MASS, CRIT_T, CRIT_P, COLOR FROM PARTICLES"
    if conditions:
        query += " WHERE " + " AND ".join(conditions)

    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as conn:
        
        return conn.execute(query, params).fetchall()

def get_color(db_path:str,
              particle_id:int
)->str:
    with sqlite3.connect(db_path) as conn:
        color = conn.execute("""
                     SELECT COLOR FROM PARTICLES WHERE PARTICLE_ID = ?
                     """,
                     (particle_id,)
                     ).fetchone()
        if color is None:
            raise ValueError(f"[ERROR]  No particle with id {particle_id}")
        return color[0]


        



        


