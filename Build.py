import os
import subprocess
import shutil

# Configuration
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
TEMP_DIR = 'temp_build'
TEX_FILE = 'notebook.tex'
PDF_NAME = 'notebook.pdf'
SKIP_DIRS = {TEMP_DIR, '.git', '.idea', '.vscode', '__pycache__'}

# LaTeX Boilerplate
TEX_HEADER = r"""\documentclass[10pt,a4paper]{article}
\usepackage{fontspec}
\setmainfont{Segoe UI}
\setmonofont{Consolas}
\usepackage[left=0.6in,right=0.6in,top=0.8in,bottom=0.6in]{geometry}
\usepackage{listings}
\usepackage{xcolor}
\usepackage{fancyhdr}
\usepackage{tocloft}
\usepackage{hyperref}
\usepackage{needspace}
\usepackage{amsmath,amssymb}
\usepackage{array}
\usepackage{enumitem}
\usepackage{multicol}

\hypersetup{
    colorlinks=true,
    linkcolor=black,
    urlcolor=blue,
    pdftitle={CP Reference Document}
}

\lstset{
    language=C++,
    basicstyle=\ttfamily\small,
    keywordstyle=\color{blue}\bfseries,
    commentstyle=\color{green!50!black},
    stringstyle=\color{red},
    breaklines=true,
    breakatwhitespace=true,
    tabsize=4,
    numbers=left,
    numberstyle=\tiny,
    frame=single,
    showstringspaces=false,
    extendedchars=true
}

\pagestyle{fancy}
\fancyhead[L]{Team Reference Document}
\fancyhead[R]{\thepage}
\fancyfoot{}

\begin{document}
\tableofcontents
\pagebreak
"""

TEX_FOOTER = r"\end{document}"


def escape_for_latex(text):
    chars = {
        '\\': r'\textbackslash{}', '&': r'\&', '%': r'\%',
        '$': r'\$', '#': r'\#', '_': r'\_', '{': r'\{',
        '}': r'\}', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}'
    }
    for k, v in chars.items():
        text = text.replace(k, v)
    return text


def build_tex():
    if os.path.exists(TEMP_DIR):
        shutil.rmtree(TEMP_DIR)
    os.makedirs(TEMP_DIR)

    file_counter = 0

    with open(TEX_FILE, 'w', encoding='utf-8') as f:
        f.write(TEX_HEADER)

        sections = [
            d for d in os.listdir(BASE_DIR)
            if os.path.isdir(os.path.join(BASE_DIR, d))
            and not d.startswith('.')
            and d not in SKIP_DIRS
        ]
        sections.sort()

        for section_index, section_name in enumerate(sections):
            display_section = section_name.replace('_', ' ')
            safe_section = escape_for_latex(display_section)
            f.write(f"\\section{{{safe_section}}}\n")

            section_path = os.path.join(BASE_DIR, section_name)

            for root, dirs, files in sorted(os.walk(section_path)):
                dirs.sort()
                files.sort(key=lambda x: (0 if x.endswith('.tex') else 1, x))

                for file in files:
                    if not (file.endswith('.tex') or file.endswith('.h') or file.endswith('.cpp')):
                        continue

                    original_filepath = os.path.join(root, file)

                    if file.endswith('.tex'):
                        rel_path = os.path.relpath(original_filepath, BASE_DIR).replace('\\', '/')
                        display_name = os.path.splitext(file)[0].replace('_', ' ')
                        safe_name = escape_for_latex(display_name)
                        input_arg = f'"{rel_path}"' if ' ' in rel_path else rel_path

                        f.write(r"\needspace{15\baselineskip}" + "\n")
                        f.write(f"\\subsection{{{safe_name}}}\n")
                        f.write(f"\\input{{{input_arg}}}\n")
                        continue

                    clean_filename = f"sec{section_index}_file{file_counter}.txt"
                    file_counter += 1

                    temp_filepath = os.path.join(TEMP_DIR, clean_filename)
                    shutil.copy2(original_filepath, temp_filepath)

                    tex_path = temp_filepath.replace('\\', '/')
                    safe_name = escape_for_latex(file)

                    f.write(r"\needspace{15\baselineskip}" + "\n")
                    f.write(f"\\subsection{{{safe_name}}}\n")
                    f.write(f"\\lstinputlisting{{{tex_path}}}\n")

        f.write(TEX_FOOTER)


def compile_pdf():
    for msg in [
        "Pass 1: Gathering Sections",
        "Pass 2: Linking ToC",
        "Pass 3: Final Alignment"
    ]:
        print(f"Building LaTeX ({msg})...")
        subprocess.run(['xelatex', '-interaction=nonstopmode', TEX_FILE], check=False)

    print(f"\nDone! Check {PDF_NAME}")


if __name__ == "__main__":
    build_tex()
    compile_pdf()

    if os.path.exists(TEMP_DIR):
        shutil.rmtree(TEMP_DIR)

    for aux in ['notebook.aux', 'notebook.log', 'notebook.toc', 'notebook.out']:
        if os.path.exists(aux):
            os.remove(aux)