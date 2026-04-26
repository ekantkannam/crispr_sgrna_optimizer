import os

def generate_cas_offinder_input(sgrna_list, pam="NGG", mismatches=3, genome_dir="human_GRCh38"):
    """
    Generates the input text file required by the Cas-OFFinder CLI.
    
    Format required by Cas-OFFinder:
    [Path to genome folder]
    [Pattern (Protospacer + PAM)]
    [Sequence 1] [Max Mismatches]
    [Sequence 2] [Max Mismatches]
    ...
    """
    input_lines = []
    
    # 1. Path to the reference genome (we'll set up a mock folder for testing)
    input_lines.append(f"/genomes/{genome_dir}")
    
    # 2. The PAM pattern. For SpCas9, the pattern is usually NNNNNNNNNNNNNNNNNNNNNGG
    # We use 'N' for the 20bp guide, and the actual PAM sequence at the end
    pattern = ("N" * 20) + pam
    input_lines.append(pattern)
    
    # 3. Add each guide sequence with the allowed mismatch threshold
    for guide in sgrna_list:
        # Assuming guide is a dictionary with a 'protospacer' key
        seq = guide.get("protospacer", "")
        # Cas-OFFinder wants the guide + PAM combined, but we'll feed it just the 20bp guide 
        # and let it use the pattern to match the PAM in the genome
        if len(seq) == 20:
            input_lines.append(f"{seq}{pam} {mismatches}")
            
    return "\n".join(input_lines)

# Quick test to make sure it formats correctly
if __name__ == "__main__":
    sample_guides = [
        {"protospacer": "GGAAGGATTGATTGAGCCCA"},
        {"protospacer": "GAGAGATGCTGAGGGTGTGA"}
    ]
    test_output = generate_cas_offinder_input(sample_guides)
    print("--- Cas-OFFinder Input Format ---")
    print(test_output)