# Tukey Morphisms

**Tukey Morphisms** is a Python package for analyzing graph transformations and structural mappings based on Tukey order concepts. It provides tools to construct graphs from adjacency matrices, check morphisms, and analyze structural properties relevant to Tukey ordering.

---

## Requirements

- Python 3.9 or higher
- See [`requirements.txt`](requirements.txt) for exact dependency versions

---

## Installation

1. **Clone the repository:**
    ```sh
    git clone https://github.com/rhettbarton/tukey-morphisms.git
    cd tukey-morphisms/Python
    ```

2. **Create and activate a virtual environment:**
    ```sh
    python3 -m venv ./venv/
    source ./venv/bin/activate   # Linux / macOS
    ```

3. **Install dependencies:**
    ```sh
    pip install -r requirements.txt
    ```

4. **Install the package in editable (development) mode:**
    ```sh
    pip install -e .
    ```

---

## Usage Example

```python
from tukey_morphisms.graph_utils import graph_from_matrix
import numpy as np

# Create an adjacency matrix
adj_matrix = np.array([
     [0, 1, 0],
     [0, 0, 1],
     [1, 0, 0]
])

# Build the graph
G = graph_from_matrix(adj_matrix)

print("Nodes:", list(G.nodes()))
print("Edges:", list(G.edges()))
```

**Command-line usage** (if CLI is provided):

```sh
python -m tukey_morphisms <options>
```

---

## Project Structure

```
tukey-morphisms/
└── Python/
     ├── tukey_morphisms/
     │   ├── __init__.py
     │   ├── graph_utils.py
     │   └── ...
     ├── tests/
     │   ├── test__graph_utils.py
     │   └── ...
     ├── requirements.txt
     ├── README.md
     └── ...
```

---

## Testing

- Run all unit tests:
  ```sh
  python -m pytest
  ```
- Run tests with coverage:
  ```sh
  pytest --cov=tukey_morphisms
  ```

---

## License

Distributed under the MIT License. See [LICENSE](../LICENSE) for details.