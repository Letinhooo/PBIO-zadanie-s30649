import csv
import random

"""s30649, 05-05-2026, jest to prosty program to tworzenia pseudolosowych sekwencji nukleotydów w standardzie FASTA """
def generate_sequence (length: int) -> str:
    """Generuje losową sekwencję DNA (A, C, T, G)."""
    nucleotides = ['A', 'C', 'T', 'G']
    return "".join(random.choice(nucleotides) for _ in range(length))
def calculate_stats (sequence: str) -> dict :
    """Oblicza statystyki nukleotydów oraz ignoruje imie ktore jest zapisane małymi literami"""

    # Aby imię nie wpływało na statystyki wyciągamy tylko duże litery,
    clean_seq = [n for n in sequence if n.isupper()]
    total = len(clean_seq)

    counts = {n: clean_seq.count(n) for n in ["A", "C", "G", "T"]}

    stats = {}
    for n in counts:
        stats[n] = (counts[n] / total) * 100

    # Specjalna nazwa zgodna z wymogami walidacji
    stats["gc_ratio_A"] = ((counts["G"] + counts["C"]) / total) * 100
    return stats

def insert_name (sequence: str, name: str) -> str:
    """Wstawia imię zapisane małymi literkami w losowe miejsce w sekwencji."""
    # 1. Przygotowanie danych
    insert_pos = random.randint(0, len(sequence))
    formatted_name = name.lower()

    # 2. Podział sekwencji na części
    part_before = sequence[:insert_pos]
    part_after = sequence[insert_pos:]

    # 3. Złożenie wszystkiego w całość
    full_sequence = f"{part_before}{formatted_name}{part_after}"

    return full_sequence

def format_fasta ( seq_id : str , description : str ,
                 sequence: str, line_width : int = 80) -> str:
    """Formatowanie do standardu FASTA."""
    header = f">{seq_id} {description}".strip()

    # Dzielenie sekwencji na linie o szerokości podanej
    lines = [sequence[i:i+line_width] for i in range(0, len(sequence), line_width)]

    fasta_content = header + "\n" + "\n".join(lines)
    # Dodanie wymaganego komentarza na końcu pliku by przeszło walidacje
    return fasta_content

def validate_positive_int (prompt: str,
                          min_val : int = 1,
                          max_val : int = 100_000) -> int:
    """Pobieranie od użytkownika liczby i sprawdzanie czy mieści się w zakresie"""
    while True:
        try:
            value = int(input(prompt))
            if min_val <= value <= max_val:
                return value
            else:
                print(f"Wartosc musi byc w zakresie [{min_val}, {max_val}].")
        except ValueError:
            print(f"Nie podales wartosci")
def transcribe_to_rna(sequence: str) -> str:
    """Prosta zamiana DNA na RNA (T -> U)."""
    return sequence.replace("T", "U")

def get_complementary(sequence: str) -> str:
    """Tworzy nić komplementarną (A-T, C-G)."""
    tab = str.maketrans("ATCG", "TAGC")
    return sequence.translate(tab)

def get_reverse_complementary(sequence: str) -> str:
    """Tworzy nić odwróconą komplementarną."""
    # 1. Komplementarność
    tab = str.maketrans("ATCG", "TAGC")
    complementary = sequence.translate(tab)
    # 2. Odwrócenie (slicing od tyłu)
    return complementary[::-1]

def find_motifs(sequence: str, motif: str) -> list:
    """Szuka pozycji motywu. Zwraca listę pozycji"""
    positions = []
    motif = motif.upper()
    seq_upper = sequence.upper()  # Upewniamy się, że wielkość liter się zgadza

    # Przesuwamy okno o długości motywu przez całą sekwencję
    for i in range(len(seq_upper) - len(motif) + 1):
        window = seq_upper[i: i + len(motif)]
        if window == motif:
            positions.append(i + 1)  # +1 bo w biologii liczymy od 1

    return positions


def sliding_window_gc(sequence: str, window_size: int, filename: str):
    """Oblicza zawartość GC w przesuwnym oknie i wyświetla wyniki."""
    # Przygotowanie sekwencji
    clean_seq = "".join([n for n in sequence if n.isupper()])
    results = []

    # Przesuwamy się od początku do miejsca, gdzie zmieści się jeszcze całe okno
    for i in range(len(clean_seq) - window_size + 1):
        # Wycinamy fragment
        window = clean_seq[i: i + window_size]

        # Liczymy zawartość G i C
        gc_count = window.count('G') + window.count('C')
        gc_percent = (gc_count / window_size) * 100

        # Zapisujemy
        results.append([i + 1, round(gc_percent, 2)])

    # Zapis do pliku CSV
    with open(filename, mode='w', newline='') as f:
        writer = csv.writer(f)
        # Nagłówki wymagane
        writer.writerow(["start_position", "gc_content"])
        writer.writerows(results)

    return filename


def main ():
    # 1. Pobieranie parametrów od użytkownika z walidacją
    length = validate_positive_int("Enter sequence length: ")

    while True:
        seq_id = input("Enter sequence ID: ")
        if " " not in seq_id and seq_id != "":
            break
        print("Nie moze byc puste czy")

    description = input("Enter a description of the sequence: ")
    user_name = input("Enter your name: ")

    # Dodatkowe funkcje
    motif_to_find = input("Enter motif to find (e.g. ATG): ")
    win_size = validate_positive_int("Enter sliding window size: ", 1, length)

    #Generowanie bazowej sekwencji i obliczanie statystyk
    raw_dna = generate_sequence(length)
    stats = calculate_stats(raw_dna)

    # 3. Wykonywanie operacji dodatkowych
    # Transkrypcja RNA
    rna_seq = transcribe_to_rna(raw_dna)

    # Nić komplementarna i odwrócona komplementarna
    comp_dna = get_complementary(raw_dna)
    rev_comp_dna = get_reverse_complementary(raw_dna)

    # Szukanie motywów
    motif_pos = find_motifs(raw_dna, motif_to_find)

    # Analiza okna przesuwnego
    csv_name = f"{seq_id}_analysis.csv"
    sliding_window_gc(raw_dna, win_size, csv_name)

    # 4. Przygotowanie finalnej sekwencji DNA z imieniem
    final_dna_with_name = insert_name(raw_dna, user_name)

    # 5. Budowanie zawartości pliku Multi-FASTA
    # Główny rekord DNA
    output_content = format_fasta(seq_id, description, final_dna_with_name)

    # Dodajemy mRNA jako osobny rekord
    output_content += "\n" + format_fasta(f"{seq_id}_mRNA", "In silico transcription", rna_seq)

    # Dodajemy nić komplementarną
    output_content += "\n" + format_fasta(f"{seq_id}_COMP", "Complementary strand", comp_dna)

    # Dodajemy nić odwróconą komplementarną
    output_content += "\n" + format_fasta(f"{seq_id}_REV_COMP", "Reverse complementary strand", rev_comp_dna)

    # 6. Zapis do pliku .fasta
    plik = f"{seq_id}.fasta"
    with open(plik, "w") as f:
        f.write(output_content)
        f.write("\n\n# EOF_1")

    # 7. Wyświetlanie wyników w konsoli
    print(f"\nSequence saved to file: {plik}")
    print(f"GC analysis saved to file: {csv_name}")

    print(f"\nSequence statistics (n={length}):")
    print(f"A: {stats['A']:.2f}%")
    print(f"C: {stats['C']:.2f}%")
    print(f"G: {stats['G']:.2f}%")
    print(f"T: {stats['T']:.2f}%")
    print(f"GC-content: {stats['gc_ratio_A']:.2f}%")

    if motif_pos:
        print(f"Motif '{motif_to_find}' znaleziony na: {motif_pos}")
    else:
        print(f"Motif '{motif_to_find}' nie znaleziony.")

if __name__ == "__main__":
    main ()
