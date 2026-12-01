#include "RecentFiles.h"
#include "praatP.h"
#include "praat_script.h" // Declara praat_executeScriptFromFile
#include <vector>
#include <string>
#include <cstdio>
#include "GuiP.h"
#include <future>


static std::vector<std::u32string> s_recentPaths;
static std::vector<std::u32string> s_activeMenuTitles;
static bool s_loaded = false;
static bool s_submenuCreated = false;

// Ramyses: usando o ffmpeg para ler arquivos de áudio (wav, mp3, flac, etc) e retornar um objeto Sound


bool isFFmpegAvailable() {
    // Redireciona stdout e stderr para NUL para não abrir janela nem sujar logs
    FILE* pipe = _wpopen(L"ffmpeg -version > NUL 2>&1", L"r");
    if (!pipe) {
        return false;
    }
    int exitCode = _pclose(pipe);
    return (exitCode == 0);
}


autoDaata Sound_readFromFFmpegWindows(MelderFile inputPath, double sampleRate, integer channels) {
    try {
		
		// verifica se o FFMPEG está presente no sistema (incluído no PATH do Windows)
		if (!isFFmpegAvailable()) {
    		Melder_throw(U"O FFmpeg não foi encontrado no sistema. Instale-o ou adicione-o ao PATH do Windows.");
		}
		
		// Monta o comando FFmpeg extraindo float 32-bit little-endian direto para stdout
		wchar_t cmd[1024];
		swprintf(cmd, sizeof(cmd),
			L"ffmpeg -loglevel error -i \"%s\" -vn -f f32le -acodec pcm_f32le -ar %.0f -ac %lld pipe:1",
			Melder_peek32toW(inputPath->path), sampleRate, (long long)channels);

		// Abre o pipe em modo binário no Windows ("rb")
		FILE* pipe = _wpopen(cmd, L"rb");
		if (!pipe) {
			Melder_throw(U"Falha ao iniciar o processo FFmpeg.");
		}

		// Lê todas as amostras para um buffer na RAM
		std::vector<float> buffer;
		float chunk[4096];
		size_t readCount;
		while ((readCount = fread(chunk, sizeof(float), 4096, pipe)) > 0) {
			buffer.insert(buffer.end(), chunk, chunk + readCount);
		}

		int exitCode = _pclose(pipe);

		integer totalFrames = buffer.size() / channels;
		if (totalFrames == 0) {
			// Melder_throw(U"Nenhum áudio foi decodificado pelo FFmpeg.");
			Melder_throw(U"FFmpeg retornou 0 frames (exit code ", exitCode, U"). Comando: ", Melder_peekWto32(cmd));
		}

		// Cria o objeto Sound do Praat na memória
		double duration = totalFrames / sampleRate;
		autoSound me = Sound_createSimple(channels, duration, sampleRate);

		// Copia os floats intercalados para a matriz my z[canal][amostra] (base 1 no Praat)
		for (integer i = 0; i < totalFrames; i++) {
			for (integer ch = 0; ch < channels; ch++) {
				my z[ch + 1][i + 1] = static_cast<double>(buffer[i * channels + ch]);
			}
		}
		return me;

	} catch (MelderError) {
        // Opção A: Se esta função for chamada dentro de fileTypeRecognizers (Data_readFromFile):
        // Limpa o erro do buffer do Praat e retorna autoDaata() vazio para o Praat tentar o próximo reconhecedor
        // ou exibir "File not recognized" normalmente sem crashar:
		Melder_clearError();
        return autoDaata();
    }
}

autoDaata Sound_readFromFFmpegWindows2(MelderFile inputPath, double sampleRate, integer channels) {
   try {
        // Verifica se o FFmpeg está presente no sistema (incluído no PATH do Windows)
        if (!isFFmpegAvailable()) {
            Melder_throw(U"O FFmpeg não foi encontrado no sistema. Instale-o ou adicione-o ao PATH do Windows.");
        }

        // 1. Cria um pipe anônimo na memória para ler apenas o STDOUT (dados PCM)
        SECURITY_ATTRIBUTES sa{};
        sa.nLength = sizeof(SECURITY_ATTRIBUTES);
        sa.bInheritHandle = TRUE;
        sa.lpSecurityDescriptor = nullptr;

        HANDLE hReadStdout = nullptr;
        HANDLE hWriteStdout = nullptr;
        if (!CreatePipe(&hReadStdout, &hWriteStdout, &sa, 0)) {
            Melder_throw(U"Falha ao criar pipe de memória para o FFmpeg.");
        }
        // Impede que o handle de leitura seja herdado pelo processo filho
        SetHandleInformation(hReadStdout, HANDLE_FLAG_INHERIT, 0);

        // 2. Configura o processo para redirecionar apenas o stdout;
        // o stderr usará a saída padrão da nova janela de console criada
        STARTUPINFOW si{};
        si.cb = sizeof(STARTUPINFOW);
        si.dwFlags = STARTF_USESTDHANDLES;
        si.hStdOutput = hWriteStdout;
        si.hStdError  = nullptr;
        si.hStdInput  = nullptr;

        PROCESS_INFORMATION pi{};

        // 3. Monta o comando via cmd.exe /c para inicializar o console e exibir o progresso (-stats)
        const wchar_t* pathW = Melder_peek32toW(inputPath->path);
        std::wstring cmd = L"cmd.exe /c \"ffmpeg -hide_banner -loglevel info -stats -i \"";
        cmd += pathW;
        cmd += L"\" -vn -f f32le -acodec pcm_f32le -ar " + std::to_wstring(static_cast<long long>(sampleRate));
        cmd += L" -ac " + std::to_wstring(static_cast<long long>(channels));
        cmd += L" pipe:1\"";

        // CreateProcessW exige um buffer mutável terminado em nulo
        std::vector<wchar_t> cmdMutable(cmd.begin(), cmd.end());
        cmdMutable.push_back(L'\0');

        // 4. Inicia o FFmpeg abrindo a janela de console com mensagens de progresso
        BOOL success = CreateProcessW(
            nullptr,
            cmdMutable.data(),
            nullptr,
            nullptr,
            TRUE,
            CREATE_NEW_CONSOLE,
            nullptr,
            nullptr,
            &si,
            &pi
        );

        // Fecha o handle de escrita no processo do Praat imediatamente
        // para que ReadFile reconheça o fim do arquivo (EOF) ao término do FFmpeg
        CloseHandle(hWriteStdout);

        if (!success) {
            CloseHandle(hReadStdout);
            Melder_throw(U"Falha ao iniciar o processo FFmpeg (erro Windows ", (integer)GetLastError(), U").");
        }

        // 5. Lê todas as amostras para um buffer na RAM enquanto a janela exibe o progresso
        std::vector<float> buffer;
        float chunk[4096];
        DWORD bytesRead = 0;

        while (ReadFile(hReadStdout, chunk, sizeof(chunk), &bytesRead, nullptr) && bytesRead > 0) {
            size_t floatsRead = bytesRead / sizeof(float);
            buffer.insert(buffer.end(), chunk, chunk + floatsRead);
        }

        // Aguarda o encerramento do processo e obtém o código de saída
        WaitForSingleObject(pi.hProcess, INFINITE);
        DWORD exitCode = 0;
        GetExitCodeProcess(pi.hProcess, &exitCode);

        CloseHandle(pi.hProcess);
        CloseHandle(pi.hThread);
        CloseHandle(hReadStdout);

        integer totalFrames = static_cast<integer>(buffer.size()) / channels;
        if (exitCode != 0 || totalFrames == 0) {
            Melder_throw(U"FFmpeg retornou 0 frames (exit code ", (integer)exitCode, U"). Comando: ", Melder_peekWto32(cmd.c_str()));
        }

        // 6. Cria o objeto Sound do Praat na memória
        double duration = totalFrames / sampleRate;
        autoSound me = Sound_createSimple(channels, duration, sampleRate);

        // Copia os floats intercalados para a matriz my z[canal][amostra] (base 1 no Praat)
        for (integer i = 0; i < totalFrames; i++) {
            for (integer ch = 0; ch < channels; ch++) {
                my z[ch + 1][i + 1] = static_cast<double>(buffer[i * channels + ch]);
            }
        }
        return me;

    } catch (MelderError) {
        Melder_clearError();
        return autoDaata();
    }
}

autoDaata Sound_readWithFFmpegFallback (MelderFile inputPath, double sampleRate = 44100.0, integer channels = 1) {
     try {
        // 1. Tenta o leitor nativo do Praat (WAV, AIFF, FLAC, MP3, OGG, etc.)
        return Sound_readFromSoundFile (inputPath);
    } catch (MelderError) {
        // Limpa o erro do Praat para tentar a conversão
        Melder_clearError ();

        // 2. Chama o FFmpeg via sistema e lê diretamente para memória
        return Sound_readFromFFmpegWindows2(inputPath, sampleRate, channels);
    }
}

static void getRecentStorageFile(MelderFile outFile) {
    MelderFolder prefDir = Melder_preferencesFolder();
    MelderFolder_getFile(prefDir, U"recent_files.txt", outFile);
}

// Escapa aspas duplas (") para ("") conforme a sintaxe de script do Praat
static std::u32string escapePraatQuotes(const std::u32string& text) {
    std::u32string escaped;
    escaped.reserve(text.size() + 8);
    for (char32 ch : text) {
        if (ch == U'"') {
            escaped += U"\"\"";
        } else {
            escaped.push_back(ch);
        }
    }
    return escaped;
}

// Extrai o caminho do arquivo de dentro de uma linha AddedMenuCommand
static std::u32string extractPathFromAddedCommand(const std::u32string& line) {
    const std::u32string marker = U"Read from file: \"\"";
    size_t start = line.find(marker);
    if (start == std::u32string::npos) return U"";

    start += marker.size();
    size_t end = line.rfind(U"\"\"\"");
    if (end == std::u32string::npos || end <= start) return U"";

    std::u32string raw = line.substr(start, end - start);
    std::u32string unescaped;
    for (size_t i = 0; i < raw.size(); i++) {
        if (raw[i] == U'"' && i + 1 < raw.size() && raw[i + 1] == U'"') {
            unescaped.push_back(U'"');
            i++;
        } else {
            unescaped.push_back(raw[i]);
        }
    }
    return unescaped;
}

void RecentFiles_load() {
    s_recentPaths.clear();
    s_loaded = true;

    structMelderFile file{};
    getRecentStorageFile(&file);

    if (!MelderFile_exists(&file)) {
        return;
    }

    try {
        autostring32 content = MelderFile_readText(&file);
        const char32* p = content.get();
        if (!p) return;

        std::u32string line;
        while (*p != U'\0') {
            if (*p == U'\r' || *p == U'\n') {
                if (!line.empty()) {
                    std::u32string path = extractPathFromAddedCommand(line);
                    if (!path.empty()) {
                        s_recentPaths.push_back(path);
                        if ((integer)s_recentPaths.size() >= MAX_RECENT_FILES) break;
                    }
                    line.clear();
                }
            } else {
                line.push_back(*p);
            }
            p++;
        }
        if (!line.empty() && (integer)s_recentPaths.size() < MAX_RECENT_FILES) {
            std::u32string path = extractPathFromAddedCommand(line);
            if (!path.empty()) {
                s_recentPaths.push_back(path);
            }
        }
    } catch (MelderError) {
        Melder_clearError();
    }
}

void RecentFiles_save() {
    try {
        structMelderFile file{};
        getRecentStorageFile(&file);

        autoMelderString outText;

        for (integer i = 0; i < (integer)s_recentPaths.size(); i++) {
            const std::u32string& fullPath = s_recentPaths[i];

            structMelderFile tempFile{};
            Melder_pathToFile(fullPath.c_str(), &tempFile);
            std::u32string fileName = MelderFile_name(&tempFile);

            std::u32string escapedTitle = escapePraatQuotes(fileName);
            std::u32string escapedPath  = escapePraatQuotes(fullPath);

            // Grava no padrão de script AddedMenuCommand do Praat
            MelderString_append(
                &outText,
                U"AddedMenuCommand: \"Objects\", \"Open\", \"",
                i + 1, U". ", escapedTitle.c_str(),
                U"\", \"Open recent\", 1, \"Read from file: \"\"",
                escapedPath.c_str(),
                U"\"\"\"\n"
            );
        }

        MelderFile_writeText_e(&file, outText.string, kMelder_textOutputEncoding::UTF8);
    } catch (MelderError) {
        Melder_clearError();
    }
}

// Mantém a lista dos títulos atualmente exibidos no submenu "Open recent"
static void clearRecentSubmenu() {
    for (const auto& title : s_activeMenuTitles) {
        try {
            // Escapa eventuais aspas no título do arquivo
            std::u32string escapedTitle = escapePraatQuotes(title);

            // Executa o comando nativo de script do Praat para remover o item do menu:
            // Remove menu command: "Objects", "Open", "1. arquivo.wav"
            autoMelderString removeScript;
            MelderString_copy(
                &removeScript,
                U"Remove menu command: \"Objects\", \"Open\", \"",
                escapedTitle.c_str(),
                U"\""
            );

            praat_executeScriptFromText(removeScript.string);
        } catch (MelderError) {
            // Ignora caso o item já tenha sido removido manualmente
            Melder_clearError();
        }
    }
    s_activeMenuTitles.clear();
}


void RecentFiles_refreshMenu() {
    if (s_recentPaths.empty()) return;

    // Limpa todos os itens antigos do submenu antes de atualizar
    clearRecentSubmenu();

    // 1. Cria o submenu pai "Open recent" apenas na primeira execução
    if (!s_submenuCreated) {
        praat_addMenuCommand(
            U"Objects",
            U"Open",
            U"Open recent",
            U"Read from file: ",
            0,
            nullptr
        );
        s_submenuCreated = true;
    }

    // 2. Adiciona cada item diretamente via API C++ (sem chamar praat_executeScriptFromFileNameWithArguments)
    for (integer i = 0; i < (integer)s_recentPaths.size(); i++) {
        const std::u32string& fullPath = s_recentPaths[i];

        structMelderFile tempFile{};
        Melder_pathToFile(fullPath.c_str(), &tempFile);

        autoMelderString title;
        MelderString_copy(&title, i + 1, U". ", MelderFile_name(&tempFile));

        // Evita adicionar o mesmo rótulo duas vezes na mesma sessão
        bool existsInMenu = false;
        for (const auto& existing : s_activeMenuTitles) {
            if (existing == title.string) {
                existsInMenu = true;
                break;
            }
        }
        if (existsInMenu) continue;

        autoMelderString scriptCmd;
        MelderString_copy(&scriptCmd, U"Read from file: \"", fullPath.c_str(), U"\"");

        praat_addMenuCommandScript(
            U"Objects",
            U"Open",
            title.string,
            U"Abrir recent",
            1,
            scriptCmd.string
        );

        s_activeMenuTitles.push_back(title.string);
    }
}


void RecentFiles_refreshMenu2() {
    // 1. Remove os itens anteriores da sessão para evitar duplicação no submenu
    for (const auto& oldTitle : s_activeMenuTitles) {
        try {
            autoMelderString scriptRemove;
            // Monta o comando de script nativo do Praat para remover o item do menu
            MelderString_copy(
                &scriptRemove,
                U"Remove menu command: \"Objects\", \"Open\", \"",
                oldTitle.c_str(),
                U"\""
            );
            praat_executeScriptFromText(scriptRemove.string);
        } catch (MelderError) {
            Melder_clearError();
        }
    }
    s_activeMenuTitles.clear();

    if (s_recentPaths.empty()) return;

    // 2. Cria o submenu pai "Open recent" apenas na primeira execução
    if (!s_submenuCreated) {
        try {
            praat_addMenuCommand(
                U"Objects",
                U"Open",
                U"Open recent",
                U"Read from file: ",
                0,
                nullptr
            );
            s_submenuCreated = true;
        } catch (MelderError) {
            Melder_clearError();
        }
    }

    // 3. Registra os títulos atuais para controle de remoção na próxima atualização
    for (integer i = 0; i < (integer)s_recentPaths.size(); i++) {
        structMelderFile tempFile{};
        Melder_pathToFile(s_recentPaths[i].c_str(), &tempFile);

        autoMelderString title;
        MelderString_copy(&title, i + 1, U". ", MelderFile_name(&tempFile));
        s_activeMenuTitles.push_back(title.string);
    }

    // 4. Executa o recent_files.txt como script do Praat para popular os itens no menu
    structMelderFile file{};
    getRecentStorageFile(&file);
    if (MelderFile_exists(&file)) {
        try {
            autoMelderString scriptCall;
            // Envolve o caminho completo do arquivo em aspas duplas caso haja espaços (ex.: "C:\Users\...")
            MelderString_copy(&scriptCall, U"\"", file.path, U"\"");
            praat_executeScriptFromFileNameWithArguments(scriptCall.string);
            
        } catch (MelderError) {
            Melder_clearError();
        }
    }
}

void RecentFiles_add(MelderFile file) {
    if (!file || MelderFile_isNull(file)) return;

    if (!s_loaded) {
        RecentFiles_load();
    }

    conststring32 fullPath = file->path;
    if (!fullPath || fullPath[0] == U'\0') return;

    std::u32string newPath(fullPath);

    // Move o arquivo para o topo se já existir na lista
    for (auto it = s_recentPaths.begin(); it != s_recentPaths.end(); ) {
        if (*it == newPath) {
            it = s_recentPaths.erase(it);
        } else {
            ++it;
        }
    }

    s_recentPaths.insert(s_recentPaths.begin(), newPath);

    if ((integer)s_recentPaths.size() > MAX_RECENT_FILES) {
        s_recentPaths.resize(MAX_RECENT_FILES);
    }

    RecentFiles_save();
    RecentFiles_refreshMenu();
}

void RecentFiles_installMenu() {
    RecentFiles_load();
    RecentFiles_refreshMenu();
}

// Ramyses: manipular o arrastar e soltar (drag and drop). 
// Quem chamou foi a função on_dropFiles() em motifEmulator.cpp, que é o callback do evento WM_DROPFILES da janela principal do Praat
void _GuiWinList_handleDragDrop(GuiObject widget, HDROP hDrop) {
    // This functions has a couple functionalities.  If you pass in 0xFFFFFFFF
    // in the second parameter then it returns the count of how many filers were
    // drag and dropped.  Otherwise, the function fills in the szName string
    // array with the current file being queried.
    const int count = DragQueryFile (hDrop, 0xFFFFFFFF, nullptr, MAX_PATH);

    // varre todos os arquivos para exibição
    TCHAR szName[MAX_PATH];

    MelderString MelderstrFiles32[count], MeldershowString32;
    for (int i = 0; i < count; i++) {
        DragQueryFile (hDrop, i, szName, MAX_PATH);
        MelderstrFiles32[i].string = (char32*) Melder_peekWto32(szName);
        MelderString_append(& MeldershowString32, Melder_integer(i + 1), U" - ", MelderstrFiles32[i].string, U"\n");		
    } 

    Melder_warning (U"Arquivos recebidos: \n", MeldershowString32.string);
    
    // Agora, carrega todos os arquivos na lista de objetos do praat
    structMelderFile fileS;     // aloca memória
    MelderFile file = &fileS;   // cria ponteiro para a struct
    MelderString command = {};  // para construir o comando de leitura do arquivo, usando a função praat_executeCommand() e o script de comandos do praat (praat_script.h)
    bool status = FALSE;
    for (int i = 0; i < count; i++) {

        Melder_pathToFile (MelderstrFiles32[i].string, file);
        MelderString_empty (&command);
        
        // adiciona arquivo na objectList através de comandos de script (arquivo praat_script.h)
        // MelderString_append (&command, U"runSystem: ");
        // MelderString_append (&command, U"ffmpeg -y -i """, file->path, U"""");		
        // MelderString_append (&command, U" -vn -ac 1 -ar 44100 """ , file->path, U""".wav");			
        // MelderString_append (&command, U"Read from file... ", file->path, U".wav");

        // No C++ do Praat, literais de string usam o prefixo U"..." (char32_t)
        // conststring32 entrada = file->path; 
        // autostring32 saida = file->path + autostring32(U".wav");

        // Melder_system (U"ffmpeg -y -i \"", entrada, U"\" -vn -ac 1 -ar 44100 \"", saida, U"\"");

        // // cria e insere os objetos na lista usando scripts
        // MelderString_append (&command, U"Read from file... ", file->path);			
        // try {
        // 	if (!praat_executeCommand (nullptr, command.string)) {
        // 		Melder_warning (U"Não foi possível ler o arquivo ", file->path, U". Verifique se o formato do arquivo é suportado e se o caminho está correto.");
        // 		continue; // pula para o próximo arquivo	
        // 	};	
        // } catch (MelderError) {
        // 	Melder_warning (U"Erro ao construir o comando para ler o arquivo ", file->path, U". Verifique se o formato do arquivo é suportado e se o caminho está correto.");
        // 	continue; // pula para o próximo arquivo
        // }	

        // TODO impleentar lista de arquvios recentes para reabertura posteriro
        // TODO verficicar extensão do arquivo e chamar a função de leitura correta (Sound_readFromFFmpegWindows, Sound_readFromFFmpegLinux, Sound_readFromFFmpegMacOS, etc)
        // TODO implementar função de leitura de arquivos de áudio usando ffmpeg (Sound_readFromFFmpegWindows, Sound_readFromFFmpegLinux, Sound_readFromFFmpegMacOS, etc
        // TODO implementar função de leitura de arquivos de vídeo usando ffmpeg (Video_readFromFFmpegWindows, Video_readFromFFmpegLinux, Video_readFromFFmpegMacOS, etc
        // TODO implementar função de leitura de arquivos de imagem usando ffmpeg (Image_readFromFFmpegWindows, Image_readFromFFmpegLinux, Image_readFromFFmpegMacOS, etc	 
        
        // /* outra forma de criar objeto e colocar na lista de objetos da janela principal */
        // autoDaata result = Sound_readFromFFmpegWindows2(file, 44100.0, 1);
        
        // autoDaata result = Data_readFromFile (file);
        autoDaata result = Sound_readWithFFmpegFallback(file, 44100.0, 1);
        // // cria objeto e coloca na lista, com nome base do arquivo
        // 1. Obtém "arquivo.mp4" e cria uma cópia mutável em UTF-32
        autostring32 nomeBase = Melder_dup(MelderFile_name(file));

        // 2. Localiza o último ponto e substitui por terminador nulo para remover a extensão
        char32* ponto = str32rchr(nomeBase.get(), U'.');
        if (ponto && ponto != nomeBase.get()) {
            *ponto = U'\0';
        }

        praat_newWithFile (result.move (), file, nomeBase.get());   // result nulifies here
        praat_updateSelection(); // já executado dentro de praat_executeCommand(...)
        UpdateWindow(widget ->window);			
    }

    // Finally, we destroy the HDROP handle so the extra memory
    // allocated by the application is released.
    DragFinish (hDrop);
    
}