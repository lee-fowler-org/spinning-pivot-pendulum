from fastapi import FastAPI, HTTPException
from fastapi.staticfiles import StaticFiles
from fastapi.responses import FileResponse
from pydantic import BaseModel
from typing import Optional
import uvicorn
from pendulum_sim import simulate_spinning_pendulum

app = FastAPI(title="Toss a PJ")

app.mount("/static", StaticFiles(directory="static"), name="static")

class SimParams(BaseModel):
    r: float = 100.0
    omega: float = 1.047
    length: float = 182.88
    g: float = 9.81
    mass: float = 90.0
    stiffness: float = 50000.0
    damping: float = 2000.0
    x0: float = 100.0
    y0: float = 0.0
    z0: float = -182.88
    vx0: float = 0.0
    vy0: float = 0.0
    vz0: float = 0.0
    t_end: float = 30.0
    n_points: int = 1200
    num_segments: int = 5
    rz: float = 0.0
    period: float = 10.0
    shear_time: Optional[float] = None

@app.get("/")
async def root():
    return FileResponse("static/index.html")

@app.get("/sw.js")
async def service_worker():
    return FileResponse("static/sw.js", media_type="application/javascript")

@app.get("/manifest.json")
async def manifest():
    return FileResponse("static/manifest.json", media_type="application/manifest+json")

@app.post("/simulate")
async def simulate(params: SimParams):
    try:
        result = simulate_spinning_pendulum(
            r=params.r,
            omega=params.omega,
            length=params.length,
            g=params.g,
            mass=params.mass,
            stiffness=params.stiffness,
            damping=params.damping,
            x0=params.x0,
            y0=params.y0,
            z0=params.z0,
            vx0=params.vx0,
            vy0=params.vy0,
            vz0=params.vz0,
            t_end=params.t_end,
            n_points=params.n_points,
            num_segments=params.num_segments,
            rz=params.rz,
            period=params.period,
            shear_time=params.shear_time,
        )
        return result
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8000)
