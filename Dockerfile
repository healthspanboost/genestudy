FROM python:3.13-slim

WORKDIR /app
COPY pyproject.toml README.md ./
COPY src ./src
RUN pip install --no-cache-dir ".[all]" && useradd -m genestudy

# User data is mounted here at runtime; never baked into the image.
VOLUME /data
WORKDIR /data
USER genestudy

ENTRYPOINT ["genestudy"]
CMD ["--help"]
