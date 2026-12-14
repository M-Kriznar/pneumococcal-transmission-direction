#!/bin/bash
set -e

IMAGE_NAME="sim_results_analyzer"
: "${BASE_DIR:?Set BASE_DIR to the results directory}"

echo "🐳 Building Docker image..."
docker build -t $IMAGE_NAME .

echo "🚀 Running analysis container..."
docker run --rm \
  -v "${BASE_DIR}:/data" \
  $IMAGE_NAME

echo "✅ Done! Check output in: ${BASE_DIR}/Result_Stats"