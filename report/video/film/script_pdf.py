"""
Writes the script of the video as a PDF for the recording, report/video/swell_script.pdf.

  python report/video/film/script_pdf.py

One block per press of the arrow key: the picture at the end of the step, the
number of the slide, what appears (grey, not to say) and the words. Every part
starts on a new page. A scene shows when it starts, counted from the start of
the part. That time assumes `WORDS_PER_MINUTE` words per minute, and a step
never takes less time than its animation.

Everything comes from `script.py`, so the PDF, the notes of the deck and the
films hold the same words. Needs the films of `film.py`, ffmpeg, and tectonic or
latexmk.
"""
import shutil
import subprocess

import script
import stage as T
from deck import STEPS, moving, still

WORK, PDF = T.WORK / "script", T.HERE.parent / "swell_script.pdf"
PRESS = 0.7  # seconds between the last word of a step and the next press of the key

HEAD = r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[default]{sourcesanspro}
\usepackage[a4paper,left=17mm,right=17mm,top=21mm,bottom=17mm,headsep=6mm,footskip=9mm]{geometry}
\usepackage{graphicx,xcolor,tikz,booktabs,array,needspace,fancyhdr,enumitem}
\usepackage[hidelinks,bookmarksnumbered=false]{hyperref}
\definecolor{deep}{HTML}{0B2F59}\definecolor{sea}{HTML}{1B5A94}\definecolor{soft}{HTML}{5F6F80}\definecolor{pale}{HTML}{E9F1F8}
\setlength{\parindent}{0pt}\setlength{\parskip}{0pt}\raggedbottom
\newcommand{\speaker}{}
\pagestyle{fancy}\fancyhf{}\renewcommand{\headrulewidth}{0pt}
\fancyhead[L]{\small\color{soft}Where do the waves come from?}
\fancyhead[R]{\small\bfseries\color{deep}\speaker}
\fancyfoot[C]{\small\color{soft}\thepage}
\newcommand{\key}{\tikz[baseline=-0.95mm]{\draw[sea,rounded corners=0.7mm,line width=0.7pt] (0,-1.75mm) rectangle (4.6mm,1.75mm);\draw[sea,->,line width=0.8pt] (1mm,0) -- (3.7mm,0);}}
\newcommand{\talk}[4]{% speaker, title, slides, minutes
  \clearpage\renewcommand{\speaker}{#1}\phantomsection\pdfbookmark[0]{#1: #2}{#1}%
  \colorbox{deep}{\begin{minipage}{\dimexpr\textwidth-2\fboxsep}\vspace{3.5mm}\hspace*{4mm}{\color{white}\LARGE\bfseries #1}\hfill{\color{white}#3, about #4 minutes}\hspace*{4mm}\\[1.2mm]
  \hspace*{4mm}{\color{white}\large #2}\vspace{3.5mm}\end{minipage}}\par\vspace{2mm}}
\newcommand{\scene}[3]{% number, title, start
  \Needspace{46mm}\vspace{5mm}{\large\bfseries\color{sea}#1\enspace #2}\hfill{\small\color{soft}#3}\par\vspace{0.6mm}{\color{sea!35}\hrule height 0.6pt}\nopagebreak\vspace{2.6mm}}
\newcommand{\step}[4]{% picture, slide, what appears, words
  \begin{minipage}[t]{47mm}\vspace{0pt}\begin{tikzpicture}\node[inner sep=0pt,anchor=north west] at (0,0) {\includegraphics[width=47mm]{#1}};
  \node[fill=deep,text=white,font=\footnotesize\bfseries,anchor=north west,inner sep=2.6pt,minimum width=6.4mm] at (0,0) {#2};\end{tikzpicture}\end{minipage}\hspace{6mm}%
  \begin{minipage}[t]{\dimexpr\textwidth-53mm}\vspace{0pt}\raggedright{\small\color{soft}\key\enspace #3}\par\vspace{1.6mm}{\fontsize{12.5}{16.5}\selectfont #4\par}\end{minipage}\par}
\newcommand{\questions}[1]{\nopagebreak\vspace{3mm}\colorbox{pale}{\begin{minipage}{\dimexpr\textwidth-2\fboxsep}\vspace{1mm}\small\raggedright\color{black!75}\textbf{For questions, not to say.} #1\vspace{1mm}\end{minipage}}\par}
\begin{document}
"""

COVER = r"""\thispagestyle{empty}\pdfbookmark[0]{Overview}{overview}
\includegraphics[width=\textwidth]{title_2.jpg}\par\vspace{7mm}
{\Huge\bfseries\color{deep}The script of the video}\par\vspace{2.5mm}
{\large\color{soft}Network Science HS26. AUTHORS.}\par\vspace{8mm}
\renewcommand{\arraystretch}{1.45}
\begin{tabular*}{\textwidth}{@{}>{\bfseries}l@{\extracolsep{\fill}}lcccc@{}}
\toprule
\normalfont\color{soft}Who & \color{soft}Part & \color{soft}Slides & \color{soft}Words & \color{soft}Minutes & \color{soft}Page\\
\midrule
ROWS
\bottomrule
\end{tabular*}\par\vspace{8mm}
{\large\bfseries\color{sea}How to record}\par\vspace{2mm}
\begin{enumerate}[leftmargin=6mm,itemsep=1.6mm,label=\textcolor{sea}{\bfseries\arabic*}]
\item Open the slides in full screen. Go to the last slide, number SETUP, and move your camera onto the circle.
\item Go to the first slide of your part and record your part in one go.
\item Every \key{} is one press of the arrow key. Press it first, then speak while the picture moves.
\item The picture waits for you. Only the sea moves until you press the key again.
\item The grey line says what appears. Do not read it out. The large text is what you say. The same words are in the notes of the slides.
\end{enumerate}
"""


def tex(words):
    """Text with the signs that LaTeX would read as commands made safe."""
    for sign in "&%#_$":
        words = words.replace(sign, "\\" + sign)
    return words.replace("²", r"\textsuperscript{2}").replace("°", r"\textdegree{}").replace("’", "'")


def clock(seconds):
    return f"{int(seconds // 60)}:{int(seconds % 60):02d}"


def duration(name, words):
    """Seconds of a step: the words or the animation, whichever takes longer, and the press of the key."""
    return max(script.seconds(words), moving(name)) + PRESS


def body():
    """The pages of the four parts, and per speaker the first slide, the last slide, the words and the seconds."""
    pages, parts, slide = {}, {}, 0
    for k, (name, who, title, steps, extra) in enumerate(script.SCRIPT):
        part = parts.setdefault(who, {"first": slide + 1, "words": 0, "seconds": 0.0})
        out = pages.setdefault(who, [])
        out.append(rf"\scene{{{k + 1}}}{{{tex(title)}}}{{starts at {clock(part['seconds'])}}}")
        for j, (what, words) in enumerate(steps):
            slide += 1
            film = f"{name}_{j + 1}"
            still(STEPS / f"{film}.mp4", WORK / f"{film}.jpg", last=True, width=720, quality=80)
            if j:
                out.append(r"\vspace{3mm}")
            out.append(rf"\step{{{film}.jpg}}{{{slide}}}{{{tex(what)}}}{{{tex(words)}}}")
            part["words"] += script.count(words)
            part["seconds"] += duration(film, words)
        part["last"] = slide
        if extra:
            out.append(rf"\questions{{{tex(extra)}}}")
    return pages, parts


def document():
    pages, parts = body()
    rows, text = [], []
    for who, part in parts.items():
        minutes = f"{part['seconds'] / 60:.1f}"
        slides = f"{part['first']} to {part['last']}"
        rows.append(rf"{who} & {tex(script.PARTS[who])} & {slides} & {part['words']} & {minutes} & \pageref{{{who}}}\\")
        text += [rf"\talk{{{who}}}{{{tex(script.PARTS[who])}}}{{slides {slides}}}{{{minutes}}}\label{{{who}}}", *pages[who]]
    whole = sum(p["seconds"] for p in parts.values()) / 60
    rows.append(rf"\midrule All & & {slide_count()} & {sum(p['words'] for p in parts.values())} & {whole:.1f} &\\")
    cover = COVER.replace("AUTHORS", script.AUTHORS).replace("ROWS", "\n".join(rows)).replace("SETUP", str(slide_count() + 1))
    return "\n".join([HEAD, cover, *text, r"\end{document}"])


def slide_count():
    return sum(len(steps) for *_, steps, _ in script.SCRIPT)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    path = WORK / "swell_script.tex"
    path.write_text(document(), encoding="utf-8")
    command = ["tectonic", path.name] if shutil.which("tectonic") else ["latexmk", "-pdf", "-interaction=nonstopmode", path.name]
    subprocess.run(command, cwd=WORK, check=True)
    shutil.copyfile(path.with_suffix(".pdf"), PDF)
    print(PDF.name, round(PDF.stat().st_size / 1e6, 1), "MB")


if __name__ == "__main__":
    main()
