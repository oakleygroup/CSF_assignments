# Usage: python CSF_assign.py RASSCF.out ground_state_RASSCF.out mapping.txt
# e.g. python CSF_assign cl4_RASSCF_s1s2.out cl4_RASSCF_s1s1.out mapping.txt

import argparse
import numpy as np
#-------------------------------------------------------------------
#read ground state output file and define orbital ordering
#-------------------------------------------------------------------
def read_gs_output(filename):
    ground_state = []
    ground_energy = 0.0
    config_string = ""
    
    with open(filename, "r") as f:
        lines = f.readlines()
    
    for i, line in enumerate(lines):
        line = line.strip()

        if line.startswith("energy"):
            parts = line.split()
            ground_energy = float(parts[-1])

        elif line.startswith("conf/sym"):
            parts = line.split()
            config_string = parts[1]

            csf_parts = lines[i + 1].split()[1:9]
            occupation_string = "".join(csf_parts)

            for character in occupation_string:
                if character in ("u", "d"):
                    ground_state.append(character)
                else:
                    ground_state.append(int(character))
            break
    
    return ground_state, ground_energy, config_string


#-------------------------------------------------------------------
#read output for spin/sym combo
#-------------------------------------------------------------------

def read_output(filename):
    root_energies = {}
    csf_configs = {}
    csf_weights = {}

    with open(filename, "r") as f:
        lines = f.readlines()

    i = 0

    while i < len(lines):
        line = lines[i].strip()

        if line.startswith("printout of CI-coefficients"):
            parts = line.split()
            root = int(parts[-1])
            csf_weights[root] = {}

            i += 1

            if i < len(lines) and lines[i].strip().startswith("energy"):
                energy_parts = lines[i].split()
                energy = float(energy_parts[-1])
                root_energies[root] = energy

            i += 1

            while i < len(lines):
                line = lines[i].strip()

                if line.startswith("printout of CI-coefficients"):
                    break

                parts = line.split()

                if len(parts) == 11 and parts[0].isdigit():
                    csf_number = int(parts[0])
                    csf_parts = parts[1:9]
                    occupation_string = "".join(csf_parts)

                    occupations = []
                    for character in occupation_string:
                        if character in ("u", "d",):
                            occupations.append(character)

                        else:
                            occupations.append(int(character))

                    if csf_number not in csf_configs:
                        csf_configs[csf_number] = occupations

                    weight = float(parts[-1])
                    csf_weights[root][csf_number] = weight

                i += 1

        else:
            i += 1

    return root_energies, csf_configs, csf_weights

#-------------------------------------------------------------------
#read mapping.txt, gives dictionary of irreps and orbital characters
#-------------------------------------------------------------------

def read_mapping(filename):
    mapping = {}

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != 2:
                raise ValueError(
                        "\nMapping file must contain: \n\n"
                        "irrep character\n\n"
                        f"Problematic line:\n{line}"
                )
            irrep = int(parts[0])
            character = parts[1]
            if irrep not in mapping:
                mapping[irrep] = []
            mapping[irrep].append(character)
    
    return mapping

#-------------------------------------------------------------------
#translate config string for spin/sym combo into orbital characters
#-------------------------------------------------------------------

def translate_config(config_string, mapping):
    orbital_characters = []
    occurrences = {}

    for digit in config_string:
        irrep = int(digit)

        if irrep not in occurrences:
            occurrences[irrep] = 0

        character = mapping[irrep][occurrences[irrep]]
        orbital_characters.append(character)
        occurrences[irrep] += 1

    return orbital_characters

#-------------------------------------------------------------------
#assign orbital transitions to CSFs
#-------------------------------------------------------------------

def assign_transition(ground_state, excited_state, orbital_characters):
    if len(ground_state) != len(excited_state):
        raise ValueError("Ground-state and excited-state occupation lists have different lengths.")
    if len(ground_state) != len(orbital_characters):
        raise ValueError("Ground-state occupations and orbital characters have different lengths.")
    
    transition = {}

    for i, ground_occupation in enumerate(ground_state):
        excited_occupation = excited_state[i]

        if ground_occupation != excited_occupation:
            transition[i] = {
                "orbital": orbital_characters[i],
                "ground": ground_occupation,
                "excited": excited_occupation
            }
    
    return transition

#-------------------------------------------------------------------
#command line interface
#-------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("rasscf_output")
    parser.add_argument("gs_output")
    parser.add_argument("mapping")

    args = parser.parse_args()

    root_energies, csf_configs, csf_weights = read_output(args.rasscf_output)
    ground_state, ground_energy, config_string = read_gs_output(args.gs_output)
    mapping = read_mapping(args.mapping)

    orbital_characters = translate_config(config_string, mapping)

    csf_transitions = {}

    for csf_number, occupations in csf_configs.items():
        transition = assign_transition(ground_state, occupations, orbital_characters)

        donor = next(item["orbital"] for item in transition.values() if item["ground"] == 2)
        acceptor = next(item["orbital"] for item in transition.values() if item["ground"] == 0)

        csf_transitions[csf_number] = f"{donor} --> {acceptor}"
    
    for root, weights in csf_weights.items():
        print(f"\nRoot {root}")
        print(f"Energy = {root_energies[root]:.6f} Hartree\n")

        headers = ["CSF number", "Weight", "Transition"]

        rows = []

        for csf_number, weight in weights.items():
            transition = csf_transitions[csf_number]
            rows.append([str(csf_number), f"{weight * 100:.1f}%", transition])

        widths = [
        max(len(headers[i]), max(len(row[i]) for row in rows))
        for i in range(3)
        ]

        def format_row(values):
            return "   ".join(
                str(value).center(widths[i])
                for i, value in enumerate(values)
            )

        separator = "-" * (sum(widths) + 6)

        print(format_row(headers))
        print(separator)

        for row in rows:
            print()
            print(format_row(row))
            print()
            print(separator)

if __name__ == "__main__":
    main()
