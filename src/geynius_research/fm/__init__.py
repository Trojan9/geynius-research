"""Foundation-model (FM) embeddings of bulk transcriptomes (protocol arm E).

Modules
-------
registry   : pinned model specifications (weights URLs, sha256, licences, preprocessing).
bulkrnabert: PyTorch re-implementation of BulkRNABert that loads the official JAX checkpoints.
atlas      : thin wrapper around the official BulkFormer package (BulkFormer-Atlas).
inputs     : locate / build / fingerprint the expression parquet inputs.
runner     : chunked, resumable embedding extraction with a run manifest.

Heavy dependencies (torch, bulkformer) are imported lazily so that the rest of the package
works without them.
"""
