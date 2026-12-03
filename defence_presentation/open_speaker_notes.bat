@echo off
setlocal
cd /d "%~dp0"

where pandoc >nul 2>&1
if errorlevel 1 (
    echo Pandoc non trovato. Installa Pandoc e riapri questo file.
    pause
    exit /b 1
)

if not exist "speaker_notes_updated.md" (
    echo File speaker_notes_updated.md non trovato nella cartella dello script.
    pause
    exit /b 1
)

pandoc "speaker_notes_updated.md" -o "speaker_notes_updated.docx"
if errorlevel 1 (
    echo Conversione non riuscita. Se il documento e aperto, chiudilo e riprova.
    pause
    exit /b 1
)

start "" "speaker_notes_updated.docx"
