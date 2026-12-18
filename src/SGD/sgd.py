import math
import json
import numpy as np
import pandas as pd
input = [5.1, 3.8, 1.6, 0.2]
'''
bias = {
        0: 0, 1: 0, 2: 0, 3: 0,
        4: -0.0260747, 5: 0.339481, 6: 0.542879, 7: -0.729046, 8: 0.806341,
        9: 0.4566, 10: 0.475939, 11: -0.564546
}

weight = {
        0: 7.52436, 1: 8.84869, 2: -19.8074, 3: -3.54702, 4: 5.22944,
        5: -2.48485, 6: 6.53303, 7: -14.6117, 8: -22.8034, 9: -4.34393,
        10: 5.99496, 11: 0.207013, 12: -1.11588, 13: -6.96244, 14: -18.3058,
        15: -5.75681, 16: -5.80779, 17: -0.535812, 18: -7.00339, 19: -8.97093,
        20: 12.2787, 21: -7.31267, 22: 1.44651,
        23: -4.53042, 24: 7.34816, 25: -5.36046,
        26: -0.124184, 27: 5.96869, 28: -5.73783,
        29: -2.75999, 30: -12.3828, 31: 0.114309,
        32: 4.90098, 33: -10.149, 34: -8.4269
}
'''
bias = [
         0, 0, 0, 0,
         -0.0260747, 0.339481, 0.542879, -0.729046, 0.806341,
         0.4566, 0.475939, -0.564546
]

weight = [
         7.52436, 8.84869, -19.8074, -3.54702, 5.22944,
         -2.48485, 6.53303, -14.6117, -22.8034, -4.34393,
         5.99496, 0.207013, -1.11588, -6.96244, -18.3058,
         -5.75681, -5.80779, -0.535812, -7.00339, -8.97093,
         12.2787, -7.31267, 1.44651,
         -4.53042, 7.34816, -5.36046,
         -0.124184, 5.96869, -5.73783,
         -2.75999, -12.3828, 0.114309,
         4.90098, -10.149, -8.4269
]
#Json 檔案
data = {
	"bias": bias,
	"weight": weight
}

with open("model_params.json", "w", encoding = "utf-8") as f:
	json.dump(data, f, indent = 4)

#存成Numpy檔案
np.savez("model_params.npz", bias = bias, weight = weight)

#===========================================================
#Load iris_lazy.data
#df = pd.read_csv('iris_lazy.data', header = None)
def load_data(filepath = 'iris_lazy.data'):
	inputs = []
	targets = []
	#df = pd.read_csv('iris_lazy.data', header = None)
	df = pd.read_csv(filepath, header = None)
	for row in df.values.tolist():
		features = row[:4]
		label = int(row[4])

		if (label == 0):
			expected = [1.0, 0.0, 0.0]
		elif (label == 1):
			expected = [0.0, 1.0, 0.0]
		else:
			expected = [0.0, 0.0, 1.0]
		inputs.append(features)
		targets.append(expected)
	return inputs, targets


#===========================================================
#class neural network
class Network:
	class Layer:
		class Neuron:
			def __init__(self, input_val, weight_val):
				self.input = input_val
				self.weight = weight_val
			def sigmoid(z):
				if z < -709:
					return 0.0
				if z > 709:
					return 1.0
				return 1/(1 + math.exp(-z))

			#def activate(self, ):
			def Run_network(inputs, weights, biases):
				hidden_weight_indices = [
        				[0, 5, 10, 15], #neuron 4
        				[1, 6, 11, 16], #neuron 5
        				[2, 7, 12, 17], #neuron 6
        				[3, 8, 13, 18], #neuron 7
        				[4, 9, 14, 19]  #neuron 8
				]

				output_weight_indices = [
        				[20, 23, 26, 29, 32], #neuron 9
        				[21, 24, 27, 30, 33], #neuron 10
        				[22, 25, 28, 31, 34]  #neuron 11
				]
				hidden_output = []
				for idx, indices in enumerate(hidden_weight_indices):
					neuron_id = idx + 4
					z = sum(inputs[i] * weights[w_idx] for i, w_idx in enumerate(indices)) + biases[neuron_id]
					final_value = Network.Layer.Neuron.sigmoid(z)
					hidden_output.append(final_value)
					print(f"Neuron{neuron_id} output is {final_value}")


				final_output = []
				for idx, indices in enumerate(output_weight_indices):
					neuron_id = idx + 9
					z = sum(hidden_output[i] * weights[w_idx] for i, w_idx in enumerate(indices)) + biases[neuron_id]
					final_value = Network.Layer.Neuron.sigmoid(z)
					final_output.append(final_value)
					print(f"Neuron{neuron_id} output is {final_value}")

				return final_output
#print(Neuron.Run_network(input, weight, bias))

#=========================
#output data save to file

final_output = Network.Layer.Neuron.Run_network(input, weight, bias)
print("Forward Propagation final output:", final_output)
result_data = {
	"input": input,
	"final_output": final_output
}

with open("final_output.json", "w", encoding = "utf-8") as f:
	json.dump(result_data, f, indent = 4)
