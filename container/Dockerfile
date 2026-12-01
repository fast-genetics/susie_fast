# susie_fast with tabix, built from source. docker build -f container/Dockerfile -t susie_fast .
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY src ./src
# selftest has four bundled cases compiled in
COPY tests/golden ./tests/golden
RUN cargo build --release --locked

FROM debian:bookworm-slim
RUN apt-get update && apt-get install -y --no-install-recommends tabix && apt-get clean
COPY --from=build /src/target/release/susie_fast /usr/local/bin/susie_fast
ENTRYPOINT ["susie_fast"]
