import os
from datetime import datetime


codon_dict = {
    "UUU": "Phe", "UUC": "Phe", "UUA": "Leu", "UUG": "Leu",
    "UCU": "Ser", "UCC": "Ser", "UCA": "Ser", "UCG": "Ser",
    "UAU": "Tyr", "UAC": "Tyr", "UAA": "STOP",
    "UAG": "STOP", "UGU": "Cys", "UGC": "Cys", "UGA": "STOP",
    "UGG": "Trp",

    "CUU": "Leu", "CUC": "Leu", "CUA": "Leu", "CUG": "Leu",
    "CCU": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "CAU": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "CGU": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",

    "AUU": "Ile", "AUC": "Ile", "AUA": "Ile", "AUG": "Met",
    "ACU": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "AAU": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "AGU": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",

    "GUU": "Val", "GUC": "Val", "GUA": "Val", "GUG": "Val",
    "GCU": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "GAU": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "GGU": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly"
}

amino_acid_wt = {
    "Ala": 71.08,  "Arg": 156.19, "Asn": 114.10, "Asp": 115.09,
    "Cys": 103.14, "Gln": 128.13, "Glu": 129.12, "Gly": 57.05,
    "His": 137.14, "Ile": 113.16, "Leu": 113.16, "Lys": 128.17,
    "Met": 131.20, "Phe": 147.18, "Pro": 97.12,  "Ser": 87.08,
    "Thr": 101.11, "Trp": 186.21, "Tyr": 163.18, "Val": 99.13
}
water_wt = 18.02


print("="*67)
print(" [ GENEFLOW ] Scanning Workspace....")
print("="*67)
print("[1] Input DNA from file")
print("[2] Type / paste DNA manually")

choice = input("Choose input method: ").strip()

if choice == "1":
    print("[1] Android")
    print("[2] Windows")
    print("[3] Linux")
    print("[4] macOS")

    choice = input("Select your operating system: ").strip()

    if choice == "1":
        base = "/storage/emulated/0"

    elif choice == "2":
        base = os.path.expanduser("~")

    elif choice == "3":
        base = os.path.expanduser("~")

    elif choice == "4":
        base = os.path.expanduser("~")
        
    elif choice == "" :
        print(" Cancelling the process!!! ")
        exit()

    else:
        print("Invalid choice, try running it again ")
        exit()

    print(f" Your base directory is : [ {base} ]")

    folder_name = input(
        "Enter your folder path relative to the base directory : "
    ).strip()

    folder_path = os.path.join(base, folder_name)

    while True:
        try:
            folder = os.listdir(f"{folder_path}")
            break

        except FileNotFoundError:
            print(" This Folder Doesn't exist, kindly check your input")
            folder_name = str(input(" Kindly enter your Folder path again : ")).strip()
            folder_path = os.path.join(base, folder_name)

        except PermissionError:
            print(" Sorry!! You don't have permission to access this folder ")
            folder_name = str(input(" Kindly enter your Folder path again : ")).strip()
            folder_path = os.path.join(base, folder_name)
    allowed = [".txt", ".fasta", ".fa"]

    if folder == []:
        print(" This folder is empty, kindly put your input files in the folder")
        exit()

    else:
        allowed_files = []

        for items in folder:
            name, extension = os.path.splitext(items)

            if extension.lower() in allowed:
                allowed_files.append(items)

        if allowed_files == []:
            print(" No supported file in this folder 📂")
            exit()

        for index, allowed_items in enumerate(allowed_files, start=1):
            print(f" [{index}] {allowed_items}")

        while True:
            try:
                choice = int(input(" Enter your choice :"))
                if choice < 1 or choice > len(allowed_files) :
                    print(" Invalid choice, please select a listed file")
                    continue
                real_input = choice - 1
                file_path = allowed_files[real_input]
                break
            except ValueError:
                print(" Invalid choice, Choice must be an integer ")

        path = os.path.join(folder_path, file_path)

        print(f" The Full file path is :[ {path} ] ")

        with open(path, "r", encoding = "utf-8") as file:
            raw_data = file.read().strip()

        if raw_data != "":
            print("-"*67)
            print("  Analyzing The Input...")
            print("-"*67)

        else:
            print(" Selected File is Empty ")
            exit()

elif choice == "2":
    raw_data = input("Paste or type your DNA sequence : ").strip().upper().replace(" ", "").replace("\n", "")
    if raw_data == "":
        print(" No Input is given, cancelling the analysis...")
        exit()
elif choice == "":
    print(" Cancelling the process!!! ")
    exit()
else:
    print("Invalid choice, try running it again ")
    exit()
timestamp = datetime.now().strftime("%d-%m-%Y_%H-%M-%S")

text_bucket = []  

def special_print(text):
    print(text)
    text_bucket.append(text)

# Fasta Parser    
def parse_fasta(data):
    fasta_seq = {}
    current_header = None
    current_seq = []

    for line in data.splitlines():
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if current_header is not None:
                fasta_seq[current_header] = "".join(current_seq).upper().replace(" ", "")

            current_header = line[1:]
            current_seq = []

        else:
            current_seq.append(line)

    if current_header is not None:
        fasta_seq[current_header] = "".join(current_seq).upper().replace(" ", "")
    return fasta_seq

#  Validator      
def is_valid_dna(dna):    
    for N_base in dna:
        if N_base not in "ATGC":
            return False
    return True

# Reverse Compliment        
def reverse_complement(dna):
            complement = dna.translate(str.maketrans("ATGC","TACG"))
            result = complement[::-1]
            return result
 
# ORF Finder                       
def find_orf(dna, min_length):
    orfs = []
    starting_position = 0
    frame_end = [0, 0, 0]
    stop_codon = ["TAA", "TAG", "TGA"]
    while True:
        start = dna.find("ATG", starting_position)
        if start == -1:
            break
        starting_position = start + 3
        if start < frame_end[start % 3]:
            continue
        orf = ""
        for s in range(start, len(dna), 3):
            codon = dna[s:s + 3]
            if len(codon) != 3:
                break
            orf = orf + codon
            if codon in stop_codon:
                if len(orf) - 3 >= min_length:
                    orf_end = s + 3
                    frame_end[start % 3] = orf_end
                    orfs.append((start + 1, orf_end, orf))
                break
    return orfs

# Nested Filter    
def inside(x,y):
    if x[0]>=y[0] and x[1]<=y[1]:
        return True
    return False
    
def remove_nested(total_orfs):
    kept = []
    for  orf1 in total_orfs:
        nested_orf = False
        for orf2 in total_orfs:
            if orf1 == orf2:
                continue
            if inside(orf1,orf2):
                nested_orf = True
        if nested_orf == False:
            kept.append(orf1)
    return kept

# Translator    
def translate(sequence):
    length = len(sequence)
    amino_list = []
    protein_wt_list = []
    for m in range(0,length,3):
        codon_now = sequence[m: m+3]
        amino_acids = codon_dict.get(codon_now)
        if amino_acids == "STOP":
            continue
        protein_wt = amino_acid_wt.get(amino_acids)
        amino_list.append(amino_acids)
        protein_wt_list.append(protein_wt)
    protein = "-".join(amino_list)
    pro_mol_wt = sum(protein_wt_list,water_wt)
        
    return protein ,pro_mol_wt ,amino_list



parsed_fasta_seq = {}
is_fasta = any(line.strip().startswith(">") for line in raw_data.splitlines())

if is_fasta:
    parsed_fasta_seq.update(parse_fasta(raw_data))

else:
    dna = raw_data.upper().strip().replace(" ", "").replace("\n", "").replace("\r", "")

    parsed_fasta_seq["Sequence"] = dna

while True:
    try:
        min_length = int(input(" The minimum ORF length should be : "))
        if min_length <0:
            print(" Minimum ORF Length should be a positive integer, please try again!!!")
            continue
        break

    except ValueError:
        print(" Minimum ORF length must be an integer, please try agiain!!!")
        
while True:
    filter_choice = str(input(" Do you want to include Nested ORFs in the analysis(Only Yes or No)? : ")).lower().strip()
    if filter_choice == "yes":
        ignore_nested = False
        break
    elif filter_choice == "no":
        ignore_nested = True
        break
    else:
        print(" The choice must be Yes or No")
        
for header, dna in parsed_fasta_seq.items():

    special_print("=" * 67)
    special_print(f" FASTA / DNA SEQUENCE : {header}")
    special_print("=" * 67)
    if dna == "":
        special_print(" There's no sequence in this Fasta record")
        continue
    if not is_valid_dna(dna):
        special_print(" Invalid DNA : only A,T,G,C  are allowed, this sequence can't be analyzed")
        continue
    special_print(" Entered sequence is a valid DNA")
    reverse_strand = reverse_complement(dna)
    
    # Sequence Analyzer
    length = len(dna)
    adenine_count = dna.count("A")
    thymine_count = dna.count("T")
    guanine_count = dna.count("G")
    cytosine_count = dna.count("C")

    gc_per = (((guanine_count + cytosine_count) / (len(dna))) * 100)
    at_per = (((adenine_count + thymine_count) / (len(dna))) * 100)
    special_print(f" [ The selected minimum length for ORF is : {min_length} ]")
    if ignore_nested == False:
        special_print(" [ Nested ORFs are included in the report ]")
    elif ignore_nested == True:
        special_print(" [ Nested ORFs are excluded in the report ]")
    

    special_print(f" \n •The length of the sequence is : {length}")
    special_print(f" •The number of Adenine bases in the sequence is : {adenine_count}")
    special_print(f" •The number of Thymine bases in the sequence is : {thymine_count}")
    special_print(f" •The number of Guanine bases in the sequence is : {guanine_count}")
    special_print(f" •The number of Cytosine bases in the sequence is : {cytosine_count}") 
    special_print(f" •AT Percentage is :{round(at_per, 2)}%")
    special_print(f" •GC Percentage is :{round(gc_per, 2)}%")
    
    forward_orfs = find_orf(dna, min_length)
    forward_tagged_orfs = []
    for (start,end,orf) in forward_orfs:
        my_tuple1 = (start,end,orf,"Forward(+)")
        forward_tagged_orfs.append(my_tuple1)
      
    reverse_orfs= find_orf(reverse_strand,min_length)
    reverse_tagged_orfs=[]
    for (start,end,orf) in reverse_orfs:
        low = ((length+1)-end)
        high = ((length+1)-start)
        my_tuple2 = (low,high,orf,"Reverse(-)")
        reverse_tagged_orfs.append(my_tuple2)
    total_orfs = forward_tagged_orfs + reverse_tagged_orfs
    if ignore_nested == False:   
        if not total_orfs:
            special_print("No ORF found")
        else :
            special_print(f" [The Total number of ORFs found are : {len(total_orfs)}]")
        for orf_number,(start,end,orf,tag) in enumerate (total_orfs,1):
            special_print(f"\n\n •This is ORF No. : {orf_number}")
            special_print(f" •It is present on {tag} strand")
            if tag == "Reverse(-)":
                special_print(f" •This ORF Starts from : {end}")
                special_print(f" •This ORF Ends at : {start} ")
            else:
                special_print(f" •This ORF Starts from : {start}")
                special_print(f" •This ORF Ends at : {end} ")
            special_print(f" •Length of this ORF is : {len(orf)}")
            mrna = orf.replace("T","U")
            special_print(f" •The Transcribed mRNA sequence is : {mrna}")
            protein ,weight ,amino_length= translate(mrna)
            special_print(f" •The Translated Protein is : {protein}")
            special_print(f" •The number of amino acid present in the protein is : {len(amino_length)}")
            special_print(f" •The molecular weight of the protein is : [{round(weight,2)} Da]")
                
    if ignore_nested == True:
        unnested_total_orfs = remove_nested(total_orfs)
        if not unnested_total_orfs:
            special_print(" No ORFs found")
        else:
            special_print(f" [Total number of ORFs found are : {len(unnested_total_orfs)}]")
        for orf_number,(start,end,orf,tag) in enumerate(unnested_total_orfs,1):
            special_print(f"\n\n •This is ORF No. : {orf_number}")
            special_print(f" •It is present on {tag} strand")
            if tag == "Reverse(-)":
                special_print(f" •This ORF Starts from : {end}")
                special_print(f" •This ORF Ends at : {start} ")
            else:
                special_print(f" •This ORF Starts from : {start}")
                special_print(f" •This ORF Ends at : {end} ")
            special_print(f" •Length of this ORF is : {len(orf)}")
            mrna = orf.replace("T","U")
            special_print(f" •The Transcribed mRNA sequence is : {mrna}")
            protein ,weight ,amino_length= translate(mrna)
            special_print(f" •The Translated Protein is : {protein}")
            special_print(f" •The number of amino acid present in the protein is : {len(amino_length)}")
            special_print(f" •The molecular weight of the protein is : [{round(weight,2)} Da]")


with open(f"analysis_{timestamp}.txt", "w", encoding = "utf-8") as output_file:
    output_file.write("\n".join(text_bucket))
print(" \n\n[ FILE SAVED ]\n Full analysis report is saved in an analysis report file with timestamp ") 
