# Compatibility with earlier requests

Version 0.1.1 accepts the same five-file point requests and verified interval bundles as the local v0.1.0 build. The public release adds object import examples and a second synthetic pairing demonstration. Existing sealed point runs can be read using their original manifest SHA-256.

For older interval bundles using paths relative to a study checkout, make each declared path relative to the copied bundle, include per-fit external verification records and calculate a new manifest digest. Retain the original bundle and digest. See [BOUNDS.md](BOUNDS.md).
