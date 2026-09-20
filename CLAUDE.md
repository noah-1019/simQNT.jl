# simQNT

This package will be a quantum network, that will support general network topologies, and performs simulations using the stabilizer formalism. These are the capabilities I want the simulator to have:

- Uses QuantumSavory.jl
  - Specifically uses the QuantumClifford.jl backend that utilizes the stabilizer formalism to efficienctly simulate many qubit systems.
  - Uses custom channel error models. I would like to have the simulator support bit flip and depolarizing noise.
  - The circuits / operations that will be ran will only be clifford.
  - Even though quantum savory has sophisticated latency / real world limitations that it is able to simulate I do not want any of that. I want the simulator to be a basic qubit routing simulator, the nodes don't need memories larger then 1 qubit to start, I do not need to handle latency or simulate real world server communication, I do not want decoherence or noisy gates. I simply want to route qubits and have either depolarizing or bit flip channel noise.   
- Supports arbitrary network topologies.

  - I want to basically hand the simulator an edge list and a list of terminal nodes and have the network be made, and simulated. 
  - Terminal nodes are nodes where states can be initialized and measured, any node that is not a terminal can still apply quantum operations but cannot perform measurements or create new states.
- The focus of this package is to allow for unicast quantum network tomography protoocols. I would like to have the input be a "probe" vector and the simulator compiles it into a path + gates. and runs them. 
  - For know we don't have to worry about gates, we will just initialized every state in the computational basis and measure in the computational basis.

  - This package should still allow for other qnt protocols, but out of the box I would like to focus on the unicast protocols 
- The simulator should be easy to read / understand I want it to be as minimal as possible, just enter in the topology, the probe, and the number of measurements and then return the number of 0 measurements. 
- The simulator needs to be optimized not to run many qubits at the same time, but rather large (20 node) networks with a single qubit many times.



## Unicast Input