FROM python:3.12-slim

WORKDIR /app

# Install system deps if needed (none required for this app)
RUN apt-get update && apt-get install -y --no-install-recommends \
    && rm -rf /var/lib/apt/lists/*

# Copy environment and install Python packages
COPY environment.yml .
# Use pip for simplicity in the container (conda not required)
RUN pip install --no-cache-dir numpy scipy fastapi uvicorn pydantic

# Copy application code
COPY app.py pendulum_sim.py ./
COPY static/ ./static/

EXPOSE 8000

CMD ["uvicorn", "app:app", "--host", "0.0.0.0", "--port", "8000"]
